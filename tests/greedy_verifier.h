#pragma once

// An independent checker of the results of the global greedy algorithm. It does not use the code of the algorithm.

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace greedy_verifier {

constexpr size_t NO_PARTNER = ~size_t(0);

/// Prefixes of the ends of simplitigs as strings; works for any k.
struct StringKeys {
    typedef std::string Key;
    int m;
    /// For each left and right end, the k-1 nucleotides read from the end inwards; for a right end, these are in the
    /// reverse complement of the simplitig.
    std::vector<std::string> left, right;

    static std::string ReverseComplement(const std::string &s) {
        std::string result(s.rbegin(), s.rend());
        for (char &c : result) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
        return result;
    }
    explicit StringKeys(int k) : m(k - 1) {}
    void Add(const std::string &simplitig) {
        left.push_back(simplitig.substr(0, m));
        right.push_back(ReverseComplement(simplitig.substr(simplitig.size() - m)));
    }
    size_t Size() const { return left.size(); }
    Key Prefix(size_t end, int d) const {
        return (end < left.size() ? left[end] : right[end - left.size()]).substr(0, d);
    }
    Key Complement(const Key &key, int) const { return ReverseComplement(key); }
};

/// Prefixes of the ends of simplitigs as 64-bit integers; works for k <= 33 and is suitable for large inputs.
struct IntegerKeys {
    typedef uint64_t Key;
    int m;
    std::vector<uint64_t> left, right;

    static uint64_t Code(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3; }
    explicit IntegerKeys(int k) : m(k - 1) {}
    void Add(const std::string &simplitig) {
        uint64_t first = 0, last = 0;
        for (int j = 0; j < m; ++j) {
            first = (first << 2) | Code(simplitig[j]);
            // The reverse complement of the last k-1 nucleotides.
            last = (last << 2) | (3 - Code(simplitig[simplitig.size() - 1 - j]));
        }
        left.push_back(first);
        right.push_back(last);
    }
    size_t Size() const { return left.size(); }
    Key Prefix(size_t end, int d) const {
        return d == 0 ? 0 : (end < left.size() ? left[end] : right[end - left.size()]) >> (2 * (m - d));
    }
    Key Complement(Key key, int d) const {
        uint64_t result = 0;
        for (int j = 0; j < d; ++j) {
            result = (result << 2) | (3 - (key & 3));
            key >>= 2;
        }
        return result;
    }
};

struct UnionFind {
    std::vector<size_t> parent;
    explicit UnionFind(size_t n) : parent(n) { std::iota(parent.begin(), parent.end(), size_t(0)); }
    size_t Find(size_t x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    }
    bool Unite(size_t x, size_t y) {
        x = Find(x);
        y = Find(y);
        if (x == y) return false;
        parent[x] = y;
        return true;
    }
};

/// Check that the given joins of the ends of simplitigs can be produced by the global greedy algorithm with some
/// tie-breaking. Simplitig i has the left end i and the right end i + n; partner[e] is the end joined to the end e
/// (NO_PARTNER if none) and overlap[e] is the length of their overlap.
///
/// The greedy algorithm repeatedly joins two ends with the largest possible overlap among all pairs of ends which may
/// be joined, until there is a single path. Two ends overlap by d if the first d nucleotides at one end equal the
/// reverse complement of the first d nucleotides at the other end (both read from the end inwards on the strand where
/// the end is a prefix). Each end may be joined once, not to itself and not to the other end of its path. In the
/// unidirectional model, a left end may only be joined to a right end.
/// Since a pair of ends which may not be joined cannot become joinable later, it suffices to check for each d that the
/// joins with overlaps at least d are valid and that no two free ends with overlap d may be joined after them.
///
/// If lower_bound is set, check instead the greedy cycle cover, where there are no restrictions except that each end is
/// joined once (in the bidirectional model, an end may even be joined to itself).
///
/// Return an empty string if the joins are valid and a description of a problem otherwise.
template <typename Keys>
std::string Verify(const Keys &keys, int k, bool complements, bool lower_bound,
                   const std::vector<size_t> &partner, const std::vector<int> &overlap) {
    typedef typename Keys::Key Key;
    const size_t n = keys.Size(), ends = 2 * n;
    if (partner.size() != ends || overlap.size() != ends) return "wrong size of the arrays";
    auto is_left = [n](size_t end) { return end < n; };
    auto describe = [&](size_t end) {
        return std::string(is_left(end) ? "left" : "right") + " end of simplitig " + std::to_string(end % n);
    };

    // Basic consistency.
    for (size_t e = 0; e < ends; ++e) {
        if (partner[e] == NO_PARTNER) continue;
        size_t p = partner[e];
        if (p >= ends) return "invalid partner of the " + describe(e);
        if (partner[p] != e) return "the join of the " + describe(e) + " is not symmetric";
        if (overlap[e] != overlap[p]) return "different overlaps of the two joined ends at the " + describe(e);
        if (overlap[e] < 0 || overlap[e] > k - 1) return "invalid overlap at the " + describe(e);
        if (p == e && !(lower_bound && complements)) return "the " + describe(e) + " is joined to itself";
        if (!complements && is_left(e) == is_left(p)) return "two ends of the same side joined at the " + describe(e);
        if (keys.Prefix(e, overlap[e]) != keys.Complement(keys.Prefix(p, overlap[e]), overlap[e])) {
            return "the " + describe(e) + " and the " + describe(p) + " do not overlap by " + std::to_string(overlap[e]);
        }
    }

    UnionFind paths(n);
    std::vector<bool> joined(ends, false);
    std::vector<std::vector<size_t>> by_overlap(k);
    for (size_t e = 0; e < ends; ++e) {
        if (partner[e] != NO_PARTNER && e <= partner[e]) by_overlap[overlap[e]].push_back(e);
    }
    std::vector<std::pair<Key, size_t>> entries;
    for (int d = k - 1; d >= 0; --d) {
        // The joins with overlap d.
        for (size_t e : by_overlap[d]) {
            size_t p = partner[e];
            joined[e] = joined[p] = true;
            if (!lower_bound && !paths.Unite(e % n, p % n)) {
                return "the join of the " + describe(e) + " and the " + describe(p) + " closes a cycle";
            }
        }
        // No two free ends overlapping by d may be joinable now.
        entries.clear();
        for (size_t e = 0; e < ends; ++e) {
            if (!joined[e]) entries.emplace_back(keys.Prefix(e, d), e);
        }
        std::sort(entries.begin(), entries.end());
        auto group_end = [&](size_t begin) {
            size_t end = begin;
            while (end < entries.size() && entries[end].first == entries[begin].first) ++end;
            return end;
        };
        // Whether some end among entries [a_begin, a_end) may be joined with some end among entries [b_begin, b_end),
        // considering in the unidirectional model only the left ends of the former and the right ends of the latter.
        std::vector<size_t> xs, ys;
        auto joinable = [&](size_t a_begin, size_t a_end, size_t b_begin, size_t b_end, std::string &message) {
            xs.clear();
            ys.clear();
            for (size_t a = a_begin; a < a_end; ++a) {
                if (complements || is_left(entries[a].second)) xs.push_back(entries[a].second);
            }
            for (size_t b = b_begin; b < b_end; ++b) {
                if (complements || !is_left(entries[b].second)) ys.push_back(entries[b].second);
            }
            for (size_t x : xs) {
                // Unless computing the lower bound, there are at most two free ends which may not be joined with x
                // (itself and the other end of its path), so the inner loop is short.
                for (size_t y : ys) {
                    if (lower_bound || (x != y && paths.Find(x % n) != paths.Find(y % n))) {
                        message = "the " + describe(x) + " and the " + describe(y) + " are free after the joins with overlap " +
                                  std::to_string(d) + " and may be joined with this overlap";
                        return true;
                    }
                }
            }
            return false;
        };
        for (size_t begin = 0; begin < entries.size();) {
            size_t end = group_end(begin);
            const Key key = entries[begin].first;
            const Key complement = keys.Complement(key, d);
            std::string message;
            if (key == complement) {
                if (joinable(begin, end, begin, end, message)) return message;
            } else if (key < complement) {
                auto other = std::lower_bound(entries.begin(), entries.end(), std::make_pair(complement, size_t(0)));
                size_t other_begin = other - entries.begin();
                if (other_begin < entries.size() && entries[other_begin].first == complement) {
                    size_t other_end = group_end(other_begin);
                    if (joinable(begin, end, other_begin, other_end, message)) return message;
                    if (joinable(other_begin, other_end, begin, end, message)) return message;
                }
            }
            begin = end;
        }
    }

    if (lower_bound) {
        // Each vertex of the overlap graph has a successor.
        for (size_t e = complements ? 0 : n; e < ends; ++e) {
            if (!joined[e]) return "the " + describe(e) + " is free in the cycle cover";
        }
        return "";
    }
    size_t free_ends = 0;
    for (size_t e = 0; e < ends; ++e) free_ends += !joined[e];
    if (n > 0 && free_ends != 2) return "there are " + std::to_string(free_ends) + " free ends instead of 2";
    for (size_t i = 1; i < n; ++i) {
        if (paths.Find(i) != paths.Find(0)) return "the simplitigs do not form a single path";
    }
    return "";
}

/// Check the joins for the simplitigs given as strings.
template <typename Keys>
std::string VerifyStrings(const std::vector<std::string> &simplitigs, int k, bool complements, bool lower_bound,
                          const std::vector<size_t> &partner, const std::vector<int> &overlap) {
    Keys keys(k);
    for (const std::string &simplitig : simplitigs) {
        if (simplitig.size() < (size_t)k) return "a simplitig shorter than k";
        keys.Add(simplitig);
    }
    return Verify(keys, k, complements, lower_bound, partner, overlap);
}

} // namespace greedy_verifier
