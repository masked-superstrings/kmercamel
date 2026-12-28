#pragma once

// The memory-efficient variant of the global greedy algorithm (see global.h), which uses a single thread.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "compact_sequences.h"
#include "global.h"

namespace greedy_detail {

/// The parameters of the memory-efficient variant which may be changed, e.g., in tests, so that also small inputs
/// are processed in the ways meant for the large ones.
struct CompactGreedyParameters {
    /// The size of the working space in bytes per simplitig, and its minimum size in total.
    double buffer_bytes_per_simplitig = 2;
    size_t min_buffer_bytes = size_t(1) << 24;
    /// The minimum number of bits for storing the number of an end, the number of its lowest bits which are stored
    /// separately from the other data of a candidate (at most 32), and the maximum number of bits of a hash.
    unsigned min_end_bits = 1, low_end_bits = 32, max_hash_bits = 64;
};
inline CompactGreedyParameters &CompactGreedyParams() {
    static CompactGreedyParameters parameters;
    return parameters;
}

/// The computation of the joins of simplitig ends by the greedy algorithm in a small space.
///
/// As GreedyJoiner, it goes over the overlap lengths d from k-1 down to 0 and for each d it joins pairs of free ends
/// with overlap d as long as there is a pair which may be joined. However, it has no lists of prefixes and suffixes.
/// Besides the simplitigs (see CompactSequences), it stores only the links of the ends, each in the lowest possible
/// number of bits, two more bits for each end, and a working space for a part of the ends.
///
/// Simplitig i has the left end 2i and the right end 2i + 1. The string of a left (right) end for an overlap length d
/// are the first (last) d nucleotides of the simplitig, and its canonical string is the smaller one of the string and
/// its reverse complement. At a given end, either the simplitig or its reverse complement starts with the canonical
/// string (if this is the string of a left end or the reverse complement of the string of a right end), or one of them
/// ends with it; with a palindromic string, both hold. Two different ends thus overlap by d if they have the same
/// canonical string and one of them is starting and the other one is ending with it. In the unidirectional model, the
/// strings are taken as they are, so the left ends are starting and the right ends are ending.
///
/// For each d, the free ends which overlap with another one are found by going through all simplitigs several times:
///  1. If there are more free ends than what fits into the working space, most of those which overlap with no other
///     one are filtered out. This uses a table with two bits for each hash value telling whether there is a starting
///     and an ending end whose canonical string has this value.
///  2. The remaining ends, called candidates, are collected in the working space with the hashes of their canonical
///     strings, sorted by them, and the ends with the same canonical string are joined. If there are too many
///     candidates, this is done separately for several ranges of the hashes. If the hash has enough bits for all strings
///     of length d, then it is a permutation of them; otherwise, the strings with the same hash are compared.
///  3. If there are too many ends even with a single hash, they are joined while going through the simplitigs by
///     two cursors without storing the ends.
class CompactGreedyJoiner {
    /// The types of ends; an end with a palindromic string has both.
    static constexpr unsigned STARTING = 1, ENDING = 2, BOTH = STARTING | ENDING;
    /// The number of ends waiting for the memory which was prefetched for them, and of the bits for the type of an end.
    static constexpr size_t QUEUE = 64;
    static constexpr unsigned TYPE_BITS = 2;

#pragma pack(push, 1)
    /// A free end which may be joined.
    struct Candidate {
        /// From the highest bits: the hash of the canonical string, the type of the end, and the number of the end
        /// without the lowest bits (32 of them, unless changed by the parameters), which are stored separately.
        uint64_t key;
        uint32_t low;
    };
#pragma pack(pop)

    const CompactSequences &sequences_;
    const size_t n_;
    /// The maximum overlap length k - 1.
    const int m_;
    const bool complements_;
    /// For a free end, the other end of its path; for a joined end, the end joined to it.
    PackedIntegers links_;
    /// For each end, whether it is free, and whether it is a candidate for the current overlap length.
    MappedArray<uint64_t> free_, candidates_;
    /// The working space, and the maximum number of candidates in it (where one more may be written).
    MappedArray<uint64_t> buffer_;
    size_t capacity_ = 0;
    RawVector<Candidate> sort_buffer_;
    /// The number of the lowest bits of the number of an end which are stored separately in a candidate, the mask of
    /// the other bits in its key, and the position and the mask of the hash in the key.
    unsigned low_end_bits_ = 32, hash_shift_ = 0;
    uint64_t high_end_mask_ = 0, hash_mask_ = 0;
    /// The number of joins and the total length saved by them.
    size_t join_count_ = 0;
    uint64_t saved_ = 0;

    /// Goes through the ends given by a bitvector in the order of their numbers.
    class EndCursor {
        const CompactSequences &sequences_;
        const uint64_t *const flags_;
        const size_t words_;
        const int d_;
        size_t word_ = ~size_t(0), block_ = ~size_t(0);
        uint64_t bits_ = 0;
        uint64_t offsets_[CompactSequences::BLOCK + 1];
        static_assert(CompactSequences::BLOCK == 64, "the ends of a block have to correspond to two words of a bitvector");

        KMERCAMEL_ALWAYS_INLINE bool NextWord() {
            for (++word_; word_ < words_; ++word_) {
                bits_ = flags_[word_];
                if (bits_ == 0) continue;
                if (block_ != word_ / 2) {
                    block_ = word_ / 2;
                    sequences_.block_offsets(block_, offsets_);
                }
                return true;
            }
            return false;
        }
    public:
        EndCursor(const CompactSequences &sequences, const uint64_t *flags, int d)
                : sequences_(sequences), flags_(flags), words_((2 * sequences.size() + 63) / 64), d_(d) {}
        /// The current end and the position of its string of length d.
        size_t end = 0;
        uint64_t position = 0;

        /// Move to the next end; return false if there is none.
        KMERCAMEL_ALWAYS_INLINE bool Next() {
            if (bits_ == 0 && !NextWord()) return false;
            const unsigned bit = __builtin_ctzll(bits_);
            bits_ &= bits_ - 1;
            end = word_ * 64 + bit;
            const uint64_t *offset = offsets_ + (word_ % 2) * 32 + bit / 2;
            position = bit % 2 ? offset[1] - d_ : offset[0];
            return true;
        }
    };

    // ----- The strings of the ends and their hashes. -----

    /// The string of the given length (or its reverse complement) at the given position.
    template <typename KeyT>
    KMERCAMEL_ALWAYS_INLINE KeyT Fetch(uint64_t position, int length, bool reverse_complement) const {
        if constexpr (std::is_same<KeyT, uint64_t>::value) {
            if (length == 0) return 0;
            const uint64_t string = sequences_.get64(position, length);
            return reverse_complement ? ReverseComplement64(string, length) : string;
        } else {
            constexpr int W = sizeof(KeyT) / sizeof(uint64_t);
            return reverse_complement ? FetchWideReverseComplement<W>(sequences_, position, length)
                                      : FetchWide<W>(sequences_, position, length);
        }
    }

    /// The canonical string of the given end whose string is at the given position, and the type of the end.
    template <typename KeyT>
    KMERCAMEL_ALWAYS_INLINE KeyT CanonicalString(size_t end, uint64_t position, int d, unsigned &type) const {
        const unsigned right = end & 1;
        const KeyT string = Fetch<KeyT>(position, d, false);
        if (!complements_) {
            type = STARTING << right;
            return string;
        }
        const KeyT reverse_complement = Fetch<KeyT>(position, d, true);
        const bool larger = reverse_complement < string;
        type = string == reverse_complement ? BOTH : STARTING << (right ^ unsigned(larger));
        return larger ? reverse_complement : string;
    }
    /// The canonical string of the given end.
    template <typename KeyT>
    KeyT CanonicalString(size_t end, int d) const {
        const SequencePlace place = sequences_.place(end >> 1);
        unsigned type;
        return CanonicalString<KeyT>(end, end & 1 ? place.offset + place.length - d : place.offset, d, type);
    }

    static KMERCAMEL_ALWAYS_INLINE uint64_t Hash(uint64_t string, uint64_t seed) {
        uint64_t x = string + (seed + 1) * 0x9E3779B97F4A7C15ULL;
        x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
        x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
        return x ^ (x >> 31);
    }
    template <int W>
    static KMERCAMEL_ALWAYS_INLINE uint64_t Hash(const WideKey<W> &string, uint64_t seed) {
        for (int i = 0; i < W; ++i) seed = Hash(string.words[i], seed);
        return seed;
    }
    /// A permutation of the integers with the given number of bits.
    static KMERCAMEL_ALWAYS_INLINE uint64_t Permute(uint64_t x, unsigned bits) {
        const uint64_t mask = (uint64_t(1) << bits) - 1;
        const unsigned shift = (bits + 1) / 2;
        x = ((x ^ (x >> shift)) * 0x9E3779B97F4A7C15ULL) & mask;
        x = ((x ^ (x >> shift)) * 0xBF58476D1CE4E5B9ULL) & mask;
        return x ^ (x >> shift);
    }
    /// The hash for the key of a candidate, i.e., without the bits below hash_shift_.
    /// If exact (which requires that 2 * d <= 64 - hash_shift_), different strings of length d have different hashes.
    template <bool EXACT, typename KeyT>
    KMERCAMEL_ALWAYS_INLINE uint64_t KeyHash(const KeyT &string, int d) const {
        if constexpr (EXACT) return d == 0 ? 0 : Permute(string, 2 * d) << (64 - 2 * d);
        else return Hash(string, 0) & hash_mask_;
    }

    KMERCAMEL_ALWAYS_INLINE Candidate MakeCandidate(uint64_t hash, unsigned type, size_t end) const {
        return {hash | (uint64_t(type) << (hash_shift_ - TYPE_BITS)) | (uint64_t(end) >> low_end_bits_),
                uint32_t(end & ((uint64_t(1) << low_end_bits_) - 1))};
    }
    /// The number of the end of the candidate.
    KMERCAMEL_ALWAYS_INLINE size_t End(const Candidate &candidate) const {
        return size_t(((candidate.key & high_end_mask_) << low_end_bits_) | candidate.low);
    }
    KMERCAMEL_ALWAYS_INLINE unsigned Type(const Candidate &candidate) const {
        return unsigned(candidate.key >> (hash_shift_ - TYPE_BITS)) & BOTH;
    }

    // ----- Joining. -----

    bool IsFree(size_t end) const { return (free_[end >> 6] >> (end & 63)) & 1; }

    /// Whether the two different free ends are the ends of the same path, and so they may not be joined.
    KMERCAMEL_ALWAYS_INLINE bool OnSamePath(size_t x, size_t y) const { return links_.get(x) == y; }

    void Join(size_t x, size_t y, int d) {
        const size_t a = links_.get(x), b = links_.get(y);
        links_.set(x, y);
        links_.set(y, x);
        links_.set(a, b);
        links_.set(b, a);
        free_[x >> 6] &= ~(uint64_t(1) << (x & 63));
        free_[y >> 6] &= ~(uint64_t(1) << (y & 63));
        ++join_count_;
        saved_ += d;
    }

    /// Join the starting ends with the ending ends as long as there is a pair which may be joined.
    /// All of them have the same canonical string, which is not palindromic.
    /// The functions store the next end of the given type and return true, or return false if there is none.
    template <typename NextStartingF, typename NextEndingF>
    void JoinOpposite(NextStartingF &&next_starting, NextEndingF &&next_ending, int d) {
        size_t x, y, other;
        bool found = next_starting(x) && next_ending(y);
        while (found) {
            if (!OnSamePath(x, y)) {
                Join(x, y, d);
                found = next_starting(x) && next_ending(y);
            } else if (next_starting(other)) {
                Join(other, y, d);
                found = next_ending(y);
            } else {
                // There are no more starting ends, so x is the last one which gets joined.
                if (next_ending(other)) Join(x, other, d);
                found = false;
            }
        }
    }

    /// Join the ends with the same palindromic string as long as there is a pair which may be joined.
    template <typename NextF>
    void JoinPalindromic(NextF &&next, int d) {
        size_t x, y, other;
        bool found = next(x) && next(y);
        while (found) {
            if (!OnSamePath(x, y)) {
                Join(x, y, d);
                found = next(x) && next(y);
            } else if (next(other)) {
                Join(x, other, d);
                x = y;
                found = next(y);
            } else {
                found = false;
            }
        }
    }

    // ----- Processing of an overlap length. -----

    /// Remove candidates which overlap with no other one by d.
    /// Some of them may be kept, depending on the seed of the hash function. Return the number of the kept candidates.
    template <typename KeyT>
    size_t FilterCandidates(int d, size_t count, uint64_t seed) {
        // For each hash value, the types of the candidates. The table is not larger than useful for the caches.
        const size_t values = std::min(32 * buffer_.size(), 16 * count);
        uint64_t *const table = buffer_.data();
        std::memset(table, 0, (values + 31) / 32 * sizeof(uint64_t));
        struct Access {
            size_t end;
            uint64_t *word;
            unsigned shift, type;
        };
        // Call process for all candidates with their places in the table, which were prefetched a while before.
        auto for_each_access = [&](auto &&process) {
            Access queue[QUEUE];
            size_t accesses = 0;
            EndCursor cursor(sequences_, candidates_.data(), d);
            while (cursor.Next()) {
                Access &access = queue[accesses % QUEUE];
                if (accesses >= QUEUE) process(access);
                ++accesses;
                const KeyT string = CanonicalString<KeyT>(cursor.end, cursor.position, d, access.type);
                const uint64_t value = uint64_t((__uint128_t(Hash(string, seed)) * values) >> 64);
                access.end = cursor.end;
                access.word = table + value / 32;
                access.shift = 2 * (value % 32);
                KMERCAMEL_PREFETCH_WRITE(access.word);
            }
            for (size_t i = accesses > QUEUE ? accesses - QUEUE : 0; i < accesses; ++i) process(queue[i % QUEUE]);
        };
        for_each_access([](const Access &access) { *access.word |= uint64_t(access.type) << access.shift; });
        size_t kept = 0;
        // (The cursor does not see the changes, as it has already read the flags of the previous ends.)
        for_each_access([&](const Access &access) {
            const bool keep = ((*access.word >> access.shift) & BOTH) == BOTH;
            kept += keep;
            candidates_[access.end >> 6] &= ~(uint64_t(!keep) << (access.end & 63));
        });
        return kept;
    }

    /// Given more candidates than the capacity, all with hashes from low to high - 1, decrease high so that some
    /// of them are not in this range anymore and remove these candidates. Return the number of the remaining ones.
    /// If this is not possible, then low is the only hash in the range.
    size_t ShrinkRange(Candidate *candidates, size_t count, uint64_t low, uint64_t &high) const {
        std::nth_element(candidates, candidates + count / 2, candidates + count,
                         [](const Candidate &a, const Candidate &b) { return a.key < b.key; });
        high = std::max(candidates[count / 2].key >> hash_shift_, low + 1);
        return std::partition(candidates, candidates + count, [&](const Candidate &candidate) {
            return candidate.key >> hash_shift_ < high;
        }) - candidates;
    }

    /// Join the ends of the given candidates, which all have the same canonical string.
    void JoinGroup(Candidate *begin, Candidate *end, const Candidate *all_end, int d) {
        // Return the function going through the ends of the given candidates.
        // What is needed for joining the ends of the following candidates is prefetched, also behind the group.
        auto ends = [this, all_end](const Candidate *current, const Candidate *last) {
            return [this, all_end, current, last](size_t &result) mutable {
                if (current == last) return false;
                if (size_t(all_end - current) > QUEUE) {
                    const size_t far = End(current[QUEUE]), near = End(current[QUEUE / 2]);
                    links_.prefetch(far);
                    KMERCAMEL_PREFETCH_WRITE(&free_[far >> 6]);
                    links_.prefetch(links_.get(near));
                }
                result = End(*current);
                ++current;
                return true;
            };
        };
        if (Type(*begin) == BOTH) {
            JoinPalindromic(ends(begin, end), d);
        } else {
            const Candidate *middle = std::partition(begin, end, [this](const Candidate &candidate) { return Type(candidate) == STARTING; });
            JoinOpposite(ends(begin, middle), ends(middle, end), d);
        }
    }

    /// Join the ends of the given candidates, among which are all candidates with the same hashes.
    template <typename KeyT, bool EXACT>
    void JoinCollected(Candidate *candidates, size_t count, int d) {
        // (The order of the candidates with the same hash and type does not matter. They are sorted also by the rest of the
        // key, since RadixSort could otherwise sort a large group of them by insertion, i.e., in quadratic time.)
        RadixSort(candidates, count, 64, 0, sort_buffer_,
                  std::min<size_t>(KMERCAMEL_GREEDY_SORT_BUFFER_BYTES, std::max<size_t>(buffer_.bytes() / 8, size_t(1) << 20)));
        // Keep only the groups of candidates with the same hash where there may be ends to be joined.
        size_t kept = 0;
        for (size_t begin = 0; begin < count;) {
            const uint64_t hash = candidates[begin].key >> hash_shift_;
            unsigned types = 0;
            size_t end = begin;
            // (The candidates are copied before it is known whether they are kept.)
            for (; end < count && candidates[end].key >> hash_shift_ == hash; ++end) {
                types |= Type(candidates[end]);
                candidates[kept + (end - begin)] = candidates[end];
            }
            if (types == BOTH && end - begin > 1) kept += end - begin;
            begin = end;
        }
        const Candidate *all_end = candidates + kept;
        for (size_t begin = 0; begin < kept;) {
            const uint64_t hash = candidates[begin].key >> hash_shift_;
            size_t end = begin;
            if constexpr (EXACT) {
                while (end < kept && candidates[end].key >> hash_shift_ == hash) ++end;
                JoinGroup(candidates + begin, candidates + end, all_end, d);
            } else {
                // Compare the strings with the first one of the group.
                KeyT first{};
                bool same = true;
                for (; end < kept && candidates[end].key >> hash_shift_ == hash; ++end) {
                    if (end + 3 * QUEUE / 4 < kept) {
                        sequences_.prefetch_place_first(End(candidates[end + 3 * QUEUE / 4]) >> 1);
                        sequences_.prefetch_place_second(End(candidates[end + QUEUE / 2]) >> 1);
                        sequences_.prefetch(sequences_.place(End(candidates[end + QUEUE / 4]) >> 1));
                    }
                    const KeyT string = CanonicalString<KeyT>(End(candidates[end]), d);
                    if (end == begin) first = string;
                    else if (!(string == first)) same = false;
                }
                if (same) {
                    JoinGroup(candidates + begin, candidates + end, all_end, d);
                } else {
                    for (size_t group = begin; group < end;) {
                        first = CanonicalString<KeyT>(End(candidates[group]), d);
                        Candidate *group_end = std::partition(candidates + group, candidates + end, [&](const Candidate &candidate) {
                            return CanonicalString<KeyT>(End(candidate), d) == first;
                        });
                        JoinGroup(candidates + group, group_end, all_end, d);
                        group = group_end - candidates;
                    }
                }
            }
            begin = end;
        }
    }

    /// Join the ends given by the flags whose canonical strings have the given hash without storing these ends.
    template <typename KeyT, bool EXACT>
    void JoinUncollected(const uint64_t *flags, uint64_t hash, int d) {
        // The strings with the given hash whose ends were already joined.
        std::vector<KeyT> processed;
        for (;;) {
            // Find a string with this hash.
            KeyT string{};
            unsigned type = 0;
            bool found = false;
            for (EndCursor cursor(sequences_, flags, d); !found && cursor.Next();) {
                string = CanonicalString<KeyT>(cursor.end, cursor.position, d, type);
                found = KeyHash<EXACT>(string, d) >> hash_shift_ == hash &&
                        std::find(processed.begin(), processed.end(), string) == processed.end();
            }
            if (!found) return;
            // Return the function going through the ends of the given type with this string.
            auto ends = [&](unsigned wanted) {
                return [&, wanted, cursor = EndCursor(sequences_, flags, d)](size_t &result) mutable {
                    while (cursor.Next()) {
                        unsigned current;
                        if (CanonicalString<KeyT>(cursor.end, cursor.position, d, current) == string && current == wanted) {
                            result = cursor.end;
                            return true;
                        }
                    }
                    return false;
                };
            };
            if (type == BOTH) JoinPalindromic(ends(BOTH), d);
            else JoinOpposite(ends(STARTING), ends(ENDING), d);
            if (EXACT) return;
            processed.push_back(string);
        }
    }

    /// Join the ends given by the flags, whose number is count.
    template <typename KeyT, bool EXACT>
    void JoinCandidates(const uint64_t *flags, size_t count, int d) {
        Candidate *const collected = reinterpret_cast<Candidate *>(buffer_.data());
        const uint64_t hashes = uint64_t(1) << (64 - hash_shift_);
        // Process the candidates with hashes from low to high - 1.
        for (uint64_t low = 0, high; low < hashes && count > 0; low = high) {
            high = hashes;
            if (count > capacity_) {
                // Select a range of hashes which is likely to have slightly fewer candidates than the capacity.
                high = low + std::max<uint64_t>(uint64_t(__uint128_t(hashes - low) * (capacity_ - capacity_ / 16) / count), 1);
            }
            size_t stored = 0, not_stored = 0;
            EndCursor cursor(sequences_, flags, d);
            while (cursor.Next()) {
                unsigned type;
                const KeyT string = CanonicalString<KeyT>(cursor.end, cursor.position, d, type);
                const uint64_t hash = KeyHash<EXACT>(string, d);
                collected[stored] = MakeCandidate(hash, type, cursor.end);
                stored += (hash >> hash_shift_) - low < high - low;
                if (stored > capacity_) {
                    if (not_stored == 0) stored = ShrinkRange(collected, stored, low, high);
                    if (stored > capacity_) {
                        // All of them have the same hash; just count the others.
                        --stored;
                        ++not_stored;
                    }
                }
            }
            if (not_stored == 0) JoinCollected<KeyT, EXACT>(collected, stored, d);
            else JoinUncollected<KeyT, EXACT>(flags, low, d);
            count -= stored + not_stored;
#ifdef KMERCAMEL_GREEDY_STATS
            std::cerr << "    hashes up to " << double(high) / hashes << ": " << stored << " + " << not_stored
                      << " candidates, " << join_count_ << " joins in total" << std::endl;
#endif
        }
    }

    /// Join the free ends with overlap d.
    template <typename KeyT>
    void JoinWithOverlap(int d) {
#ifdef KMERCAMEL_GREEDY_STATS
        auto stats_start = KMERCAMEL_STATS_NOW();
        std::cerr << "  level d=" << d << ": " << 2 * (n_ - join_count_) << " free ends" << std::endl;
#endif
        size_t count = 2 * (n_ - join_count_);
        const uint64_t *flags = free_.data();
        if (count > capacity_) {
            std::memcpy(candidates_.data(), free_.data(), free_.bytes());
            flags = candidates_.data();
            // Filter the candidates as long as it helps; each time with a different hash function.
            for (uint64_t seed = 1;; ++seed) {
                const size_t before = count;
                count = FilterCandidates<KeyT>(d, count, seed);
#ifdef KMERCAMEL_GREEDY_STATS
                std::cerr << "    filter: " << count << " candidates, " << KMERCAMEL_STATS_SINCE(stats_start) << " s" << std::endl;
#endif
                if (count <= capacity_ || count >= before - before / 4) break;
            }
        }
        if constexpr (std::is_same<KeyT, uint64_t>::value) {
            if (unsigned(2 * d) <= 64 - hash_shift_ && CompactGreedyParams().max_hash_bits >= 64) {
                JoinCandidates<KeyT, true>(flags, count, d);
            } else {
                JoinCandidates<KeyT, false>(flags, count, d);
            }
        } else {
            JoinCandidates<KeyT, false>(flags, count, d);
        }
#ifdef KMERCAMEL_GREEDY_STATS
        std::cerr << "    finished, " << KMERCAMEL_STATS_SINCE(stats_start) << " s" << std::endl;
#endif
    }

    // ----- The resulting path. -----

    /// Return the length of the longest overlap (at most k - 1) of a simplitig with the given last k - 1 nucleotides
    /// and a simplitig with the given first k - 1 nucleotides.
    template <typename KeyT>
    int LongestOverlap(const KeyT &last, const KeyT &first) const {
        int d = m_;
        if constexpr (!std::is_same<KeyT, uint64_t>::value) {
            constexpr int W = sizeof(KeyT) / sizeof(uint64_t);
            for (; d > 32; --d) {
                // Compare the 32 nucleotides at the beginning and then everything.
                if (Extract64(last, 2 * d - 64) != Extract64(first, 2 * m_ - 64)) continue;
                const KeyT suffix = KeepLow(last, 2 * d);
                bool same = true;
                for (int word = 0; word < W; ++word) same &= Extract64(suffix, 64 * word) == Extract64(first, 2 * (m_ - d) + 64 * word);
                if (same) return d;
            }
        }
        if (d == 0) return 0;
        // The nucleotides are moved to the top bits.
        const uint64_t suffix = Extract64(last, 0), prefix = Extract64(first, 2 * (m_ - d)) << (64 - 2 * d);
        for (; d > 0; --d) {
            if (((suffix << (64 - 2 * d)) ^ prefix) >> (64 - 2 * d) == 0) return d;
        }
        return 0;
    }

    template <typename KeyT, typename VisitF>
    void VisitPath(VisitF &&visit, const CompactIntegers *values) const {
        // The simplitigs are prefetched in steps: first, the end by which the simplitig is entered is found, and then
        // the place of the simplitig and its nucleotides are brought to the cache.
        constexpr size_t STAGE = 8, ITEMS = 4 * STAGE;
        struct Item {
            size_t entry;
            SequencePlace place;
        };
        Item items[ITEMS];
        // The first free end, which has to be a left one in the unidirectional model.
        size_t word = 0;
        const uint64_t allowed = complements_ ? ~uint64_t(0) : 0x5555555555555555ULL;
        while ((free_[word] & allowed) == 0) ++word;
        size_t entry = 64 * word + __builtin_ctzll(free_[word] & allowed);
        uint64_t saved = 0;
        int previous_overlap = -1;
        for (size_t step = 0; step < n_ + 3 * STAGE; ++step) {
            if (step < n_) {
                items[step % ITEMS].entry = entry;
                sequences_.prefetch_place_first(entry >> 1);
                if (values != nullptr) values->prefetch_first(entry >> 1);
                // The simplitig is left through its other end.
                entry = links_.get(entry ^ 1);
            }
            if (step >= STAGE && step - STAGE < n_) {
                const Item &item = items[(step - STAGE) % ITEMS];
                sequences_.prefetch_place_second(item.entry >> 1);
                if (values != nullptr) values->prefetch_second(item.entry >> 1);
            }
            if (step >= 2 * STAGE && step - 2 * STAGE < n_) {
                Item &item = items[(step - 2 * STAGE) % ITEMS];
                item.place = sequences_.place(item.entry >> 1);
                sequences_.prefetch(item.place);
            }
            if (step < 3 * STAGE) continue;
            const size_t position = step - 3 * STAGE;
            const Item &item = items[position % ITEMS];
            const bool reversed = item.entry & 1;
            int next_overlap = -1;
            if (position + 1 < n_) {
                const Item &next = items[(position + 1) % ITEMS];
                const bool next_reversed = next.entry & 1;
                const KeyT last = Fetch<KeyT>(item.place.offset + (reversed ? 0 : item.place.length - m_), m_, reversed);
                const KeyT first = Fetch<KeyT>(next.place.offset + (next_reversed ? next.place.length - m_ : 0), m_, next_reversed);
                next_overlap = LongestOverlap(last, first);
                saved += next_overlap;
            }
            visit(item.entry >> 1, item.place, reversed, previous_overlap, next_overlap);
            previous_overlap = next_overlap;
        }
        if (saved != saved_) throw std::logic_error("internal error: the overlaps differ from those found by the greedy algorithm");
    }
public:
    /// Each simplitig must have at least k nucleotides.
    CompactGreedyJoiner(const CompactSequences &sequences, int k, bool complements)
            : sequences_(sequences), n_(sequences.size()), m_(k - 1), complements_(complements) {
        if (k < 1 || k > 127) throw std::invalid_argument("k must be between 1 and 127");
        if (n_ == 0) throw std::invalid_argument("input cannot be empty");
        const CompactGreedyParameters &parameters = CompactGreedyParams();
        unsigned end_bits = std::max(1u, parameters.min_end_bits);
        while ((uint64_t(2 * n_ - 1) >> end_bits) > 0) ++end_bits;
        links_ = PackedIntegers(2 * n_, end_bits);
        for (size_t end = 0; end < 2 * n_; ++end) links_.set(end, end ^ 1);
        free_ = MappedArray<uint64_t>((2 * n_ + 63) / 64);
        for (size_t end = 0; end < 2 * n_; end += 64) free_[end / 64] = 2 * n_ - end < 64 ? (uint64_t(1) << (2 * n_ - end)) - 1 : ~uint64_t(0);
        low_end_bits_ = std::min(32u, parameters.low_end_bits);
        const unsigned high_end_bits = end_bits > low_end_bits_ ? end_bits - low_end_bits_ : 0;
        hash_shift_ = high_end_bits + TYPE_BITS;
        high_end_mask_ = (uint64_t(1) << high_end_bits) - 1;
        const unsigned hash_bits = std::min(64 - hash_shift_, std::max(1u, parameters.max_hash_bits));
        hash_mask_ = ~uint64_t(0) << (64 - hash_bits);
    }

    /// Find all joins.
    void Compute() {
        const CompactGreedyParameters &parameters = CompactGreedyParams();
        // (There has to be a place for at least two candidates.)
        const size_t buffer_bytes = std::max({parameters.min_buffer_bytes, size_t(parameters.buffer_bytes_per_simplitig * double(n_)), 2 * sizeof(Candidate)});
        buffer_ = MappedArray<uint64_t>((buffer_bytes + 7) / 8);
        capacity_ = buffer_.bytes() / sizeof(Candidate) - 1;
        candidates_ = MappedArray<uint64_t>(free_.size());
        for (int d = m_; d >= 0; --d) {
            if (join_count_ + 1 < n_) {
                if (d <= 32) JoinWithOverlap<uint64_t>(d);
                else if (d <= 64) JoinWithOverlap<WideKey<2>>(d);
                else JoinWithOverlap<WideKey<4>>(d);
            }
            WriteLog(std::to_string(d) + "-overlaps finished, " + std::to_string(n_ - join_count_) + " sequences remain, total length " +
                     std::to_string(sequences_.total_length() - saved_) + ".");
        }
        buffer_.release();
        candidates_.release();
        sort_buffer_.clear();
        if (join_count_ + 1 != n_) throw std::logic_error("internal error: the joins do not form a single path");
    }

    /// Whether the end is joined to no end; there are two such ends in the result.
    bool is_free(size_t end) const { return IsFree(end); }
    /// The end joined to the given end; the end must not be free.
    size_t partner(size_t end) const { return links_.get(end); }

    /// Call visit(index of the simplitig, its place, whether it is reverse complemented, its overlap with the previous
    /// simplitig, its overlap with the next simplitig) for the simplitigs in their order on the path given by the joins.
    /// The overlap is -1 for the first and the last simplitig of the path, respectively.
    /// If reverse complements are considered and there are thus two paths which are reverse complements of one another,
    /// visit only the one starting in the end with the lowest number.
    /// If values belonging to the simplitigs are given, they are brought to the cache before the simplitigs are visited.
    ///
    /// The overlaps are not stored: they are the longest ones (of at most k - 1 nucleotides) of the consecutive
    /// simplitigs. Indeed, if two ends joined with overlap d overlapped also by more nucleotides, they were both free
    /// when joining the ends with that overlap, and as they were not joined then, they were the ends of the same path.
    /// However, this does not change as long as both are free, so they could not be joined later.
    template <typename VisitF>
    void ForEachOnPath(VisitF &&visit, const CompactIntegers *values = nullptr) const {
        if (m_ <= 32) VisitPath<uint64_t>(visit, values);
        else VisitPath<WideKey<4>>(visit, values);
    }
};

} // namespace greedy_detail

/// Compute the masked superstring of the k-mers of the given simplitigs as Global but in a small space (see
/// CompactGreedyJoiner) by a single thread. The superstring may differ from the one of Global, as ties are broken in
/// a different way, but it is also a result of the global greedy algorithm. Return its length.
inline size_t GlobalCompact(const CompactSequences &simplitigs, std::ostream &of, int k, bool complements) {
    greedy_detail::CompactGreedyJoiner joiner(simplitigs, k, complements);
    joiner.Compute();
    WriteLog("Finished 2. part: Hamiltonian path.");
    greedy_detail::SuperstringStatistics statistics;
    {
        OutputBuffer out(of);
        joiner.ForEachOnPath([&](size_t, const SequencePlace &simplitig, bool reversed, int, int next_overlap) {
            greedy_detail::WriteMaskedSimplitig(simplitigs, simplitig, reversed, next_overlap, k, out, statistics);
        });
    }
    WriteSuperstringLog(statistics.length, "min-one", statistics.mask);
    return statistics.length;
}
