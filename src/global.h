#pragma once

#include <vector>
#include <iostream>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <mutex>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>

#include "threads.h"
#include "output_buffer.h"
#include "kmers.h"
#include "khash.h"
#include "khash_utils.h"
#include "sequences.h"
#include "simplitigs.h"
#include "kmer_set.h"

/// A path (or a cycle cover) in the overlap graph given by the successor of each vertex and the length of their overlap.
typedef std::pair<std::vector<size_t>, std::vector<unsigned char>> overlapPath;

// The parameters of the greedy algorithm below. They can be set to small values when compiling in order to test
// the handling of the boundaries of blocks and the other special cases on small inputs.
/// The number of suffixes merged at once.
#ifndef KMERCAMEL_GREEDY_BATCH
#define KMERCAMEL_GREEDY_BATCH 256
#endif
/// The number of suffixes waiting for being joined.
#ifndef KMERCAMEL_GREEDY_QUEUE
#define KMERCAMEL_GREEDY_QUEUE 64
#endif
/// The number of 64-bit suffixes in a block of a list.
#ifndef KMERCAMEL_GREEDY_BLOCK_ENTRIES
#define KMERCAMEL_GREEDY_BLOCK_ENTRIES (1 << 13)
#endif
/// The minimum number of entries of joined ends in a list for which they are removed all at once.
#ifndef KMERCAMEL_GREEDY_CLEANUP_THRESHOLD
#define KMERCAMEL_GREEDY_CLEANUP_THRESHOLD (1 << 12)
#endif
/// The maximum number of entries sorted by insertion sort and the maximum size of the buffer for sorting.
#ifndef KMERCAMEL_GREEDY_SORT_SMALL
#define KMERCAMEL_GREEDY_SORT_SMALL 48
#endif
#ifndef KMERCAMEL_GREEDY_SORT_BUFFER_BYTES
#define KMERCAMEL_GREEDY_SORT_BUFFER_BYTES (size_t(1) << 25)
#endif
/// The minimum number of simplitigs for which their order on the path is found by following the path from several
/// simplitigs at once, and the number of these simplitigs.
#ifndef KMERCAMEL_PATH_ORDER_MIN_SIZE
#define KMERCAMEL_PATH_ORDER_MIN_SIZE (1 << 14)
#endif
#ifndef KMERCAMEL_PATH_ORDER_STARTS
#define KMERCAMEL_PATH_ORDER_STARTS 128
#endif
/// How many simplitigs ahead of the one being written the position of a simplitig and its nucleotides are prefetched.
#ifndef KMERCAMEL_AHEAD_FAR
#define KMERCAMEL_AHEAD_FAR 24
#define KMERCAMEL_AHEAD_NEAR 12
#endif

// If KMERCAMEL_GREEDY_STATS is defined, the sizes of the lists and the times for each overlap length are printed.
#ifdef KMERCAMEL_GREEDY_STATS
#define KMERCAMEL_STATS_NOW() std::chrono::steady_clock::now()
#define KMERCAMEL_STATS_SINCE(start) (std::chrono::duration<double>(std::chrono::steady_clock::now() - (start)).count())
#endif


/// The joins of the ends of simplitigs selected by the greedy algorithm.
///
/// Each of the n simplitigs has two ends: simplitig i has the left end i and the right end i + n.
/// Joining two ends with overlap d means merging the two simplitigs at these ends so that they share d nucleotides.
/// In the unidirectional model, a right end is always joined with a left end. In the bidirectional model, also two left
/// ends or two right ends may be joined, in which case one of the two simplitigs gets reverse complemented.
///
/// In terms of the overlap graph, whose vertices are the simplitigs (vertex i) and in the bidirectional model also their
/// reverse complements (vertex i + n): the string of the vertex v starts at the end v and ends at the opposite end
/// of the same simplitig, and joining this opposite end with an end w corresponds to the edge from v to the vertex w
/// (and, in the bidirectional model, also to the complementary edge between the reverse complements of w and v).
class SimplitigJoins {
    size_t n_ = 0;
    /// The end joined to each end; only one of the two arrays is used depending on the number of ends.
    RawVector<uint32_t> partners32_;
    RawVector<uint64_t> partners64_;
    /// The overlap of each end with the end joined to it, or FREE.
    RawVector<uint8_t> overlaps_;
public:
    static constexpr uint8_t FREE = 0xFF;

    SimplitigJoins() = default;
    SimplitigJoins(size_t n, RawVector<uint32_t> &&partners, RawVector<uint8_t> &&overlaps)
            : n_(n), partners32_(std::move(partners)), overlaps_(std::move(overlaps)) {}
    SimplitigJoins(size_t n, RawVector<uint64_t> &&partners, RawVector<uint8_t> &&overlaps)
            : n_(n), partners64_(std::move(partners)), overlaps_(std::move(overlaps)) {}

    /// The number of simplitigs.
    size_t size() const { return n_; }
    /// The number of ends.
    size_t ends() const { return 2 * n_; }
    /// The other end of the same simplitig.
    size_t opposite(size_t end) const { return end < n_ ? end + n_ : end - n_; }
    /// Whether the end is joined to no end.
    bool is_free(size_t end) const { return overlaps_[end] == FREE; }
    /// The overlap of the end with the end joined to it; the end must not be free.
    int overlap(size_t end) const { return overlaps_[end]; }
    /// The end joined to the given end; the end must not be free.
    size_t partner(size_t end) const { return partners32_.empty() ? partners64_[end] : partners32_[end]; }
    /// Bring the overlap of the end to the cache.
    KMERCAMEL_ALWAYS_INLINE void prefetch_overlap(size_t end) const {
        KMERCAMEL_PREFETCH(&overlaps_[end]);
    }

    /// The vertices of a path in the overlap graph in their order.
    class Order {
        friend class SimplitigJoins;
        RawVector<uint32_t> vertices32_;
        RawVector<uint64_t> vertices64_;
    public:
        size_t size() const { return vertices32_.empty() ? vertices64_.size() : vertices32_.size(); }
        size_t operator[](size_t index) const { return vertices32_.empty() ? vertices64_[index] : vertices32_[index]; }
    };

    /// Return the vertices of the path in the overlap graph which starts in the given vertex (whose end must be free).
    /// The joins must form a single path, which is the case for the result of the greedy algorithm.
    Order PathOrder(size_t start) const {
        Order order;
        if (partners32_.empty()) ComputePathOrder(partners64_.data(), start, order.vertices64_);
        else ComputePathOrder(partners32_.data(), start, order.vertices32_);
        return order;
    }
private:
    /// Following the path from its start means a cache miss for each simplitig, each of which has to wait for the
    /// previous one. Therefore, the path is followed from many simplitigs at once in both directions until reaching
    /// a simplitig which was already visited, and the order is then assembled from the visited parts.
    /// With more threads, each of them follows the path from its own simplitigs.
    template <typename IdT>
    void ComputePathOrder(const IdT *partners, size_t start, RawVector<IdT> &order) const {
        const size_t n = n_;
        order.resize(n);
        auto opposite_end = [n](size_t end) { return end < n ? end + n : end - n; };
        auto simplitig_of = [n](size_t end) { return end < n ? end : end - n; };
        constexpr size_t MIN_SIZE = KMERCAMEL_PATH_ORDER_MIN_SIZE;
        if (n < MIN_SIZE) {
            size_t count = 0;
            for (size_t vertex = start; count < n;) {
                order[count++] = vertex;
                size_t exit = opposite_end(vertex);
                if (overlaps_[exit] == FREE) break;
                vertex = partners[exit];
            }
            if (count != n) throw std::invalid_argument("the joins do not form a single path");
            return;
        }

        const size_t threads = RangeParts(n, Threads(), MIN_SIZE);
        const bool concurrent = threads > 1;
        const size_t STARTS = KMERCAMEL_PATH_ORDER_STARTS * threads;
        // A walk from one of the selected simplitigs in one of the two directions.
        struct Walk {
            /// The end through which the last visited simplitig is left.
            size_t exit;
            /// The ends through which the visited simplitigs (without the first one) were entered.
            RawVector<IdT> entries;
            /// The end of an already visited simplitig where the walk stopped; 2n if it stopped at the end of the path.
            size_t stop = 0;
        };
        std::vector<uint64_t> visited((n + 63) / 64, 0);
        auto is_visited = [&](size_t simplitig) { return (visited[simplitig >> 6] >> (simplitig & 63)) & 1; };
        auto set_visited = [&](size_t simplitig) { visited[simplitig >> 6] |= uint64_t(1) << (simplitig & 63); };
        // The selected simplitigs: the first one of the path and others spread over all simplitigs.
        std::vector<size_t> selected{simplitig_of(start)};
        set_visited(selected[0]);
        for (size_t i = 1; i < STARTS; ++i) {
            size_t simplitig = i * (n / STARTS) + i * (n % STARTS) / STARTS;
            if (is_visited(simplitig)) continue;
            set_visited(simplitig);
            selected.push_back(simplitig);
        }
        // The walk 2 * i leaves the i-th selected simplitig through its right end and the walk 2 * i + 1 through its left end.
        std::vector<Walk> walks(2 * selected.size());
        for (size_t i = 0; i < walks.size(); ++i) walks[i].exit = i % 2 == 0 ? selected[i / 2] + n : selected[i / 2];
        ParallelFor(threads, [&](size_t part, int) {
            // A walk of this thread with the end through which it is about to enter the next simplitig (if entering).
            struct Active {
                Walk *walk;
                size_t entry;
                bool entering;
            };
            std::vector<Active> active;
            for (size_t i = walks.size() * part / threads; i < walks.size() * (part + 1) / threads; ++i) active.push_back({&walks[i], 0, false});
            uint64_t *const visited_words = visited.data();
            while (!active.empty()) {
                for (size_t a = 0; a < active.size();) {
                    Active &current = active[a];
                    Walk &walk = *current.walk;
                    bool stopped = false;
                    if (current.entering) {
                        // Visit the simplitig unless some walk has already visited it (possibly one of another thread).
                        const size_t simplitig = simplitig_of(current.entry);
                        const uint64_t bit = uint64_t(1) << (simplitig & 63);
                        uint64_t before;
                        if (concurrent) {
                            before = __atomic_fetch_or(&visited_words[simplitig >> 6], bit, __ATOMIC_RELAXED);
                        } else {
                            before = visited_words[simplitig >> 6];
                            visited_words[simplitig >> 6] = before | bit;
                        }
                        if (before & bit) {
                            walk.stop = current.entry;
                            stopped = true;
                        } else {
                            walk.entries.push_back(current.entry);
                            walk.exit = opposite_end(current.entry);
                        }
                    }
                    if (!stopped) {
                        if (overlaps_[walk.exit] == FREE) {
                            walk.stop = 2 * n;
                            stopped = true;
                        } else {
                            // Bring what is needed for visiting the next simplitig to the cache in the meantime.
                            current.entry = partners[walk.exit];
                            current.entering = true;
                            KMERCAMEL_PREFETCH_WRITE(&visited_words[simplitig_of(current.entry) >> 6]);
                            const size_t next_exit = opposite_end(current.entry);
                            KMERCAMEL_PREFETCH(&overlaps_[next_exit]);
                            KMERCAMEL_PREFETCH(&partners[next_exit]);
                        }
                    }
                    if (stopped) {
                        active[a] = active.back();
                        active.pop_back();
                    } else {
                        ++a;
                    }
                }
            }
        }, int(threads));

        // Assemble the order. A walk stops at a selected simplitig, or at the simplitig visited as the last one by
        // the walk going in the opposite direction, or at the end of the path.
        std::vector<std::pair<size_t, size_t>> selected_index, last_visited;
        for (size_t i = 0; i < selected.size(); ++i) selected_index.emplace_back(selected[i], i);
        for (size_t i = 0; i < walks.size(); ++i) {
            if (!walks[i].entries.empty()) {
                last_visited.emplace_back(simplitig_of(walks[i].entries[walks[i].entries.size() - 1]), i);
            }
        }
        std::sort(selected_index.begin(), selected_index.end());
        std::sort(last_visited.begin(), last_visited.end());
        auto find = [](const std::vector<std::pair<size_t, size_t>> &pairs, size_t key) -> size_t {
            auto found = std::lower_bound(pairs.begin(), pairs.end(), std::make_pair(key, size_t(0)));
            return found != pairs.end() && found->first == key ? found->second : ~size_t(0);
        };
        size_t count = 0;
        // The selected simplitig where the assembled part of the path ends and the end through which it is entered.
        size_t current = 0, entry = start;
        for (;;) {
            if (count >= n) throw std::invalid_argument("the joins do not form a single path");
            order[count++] = entry;
            // The walk continuing from the simplitig in the direction of the path.
            Walk *walk = &walks[2 * current + (entry < n ? 0 : 1)];
            if (count + walk->entries.size() > n) throw std::invalid_argument("the joins do not form a single path");
            for (size_t i = 0; i < walk->entries.size(); ++i) order[count++] = walk->entries[i];
            walk->entries.clear();
            if (walk->stop == 2 * n) break;
            size_t next = find(selected_index, simplitig_of(walk->stop));
            if (next == ~size_t(0)) {
                // The rest up to the next selected simplitig was visited in the opposite direction.
                size_t opposite_walk = find(last_visited, simplitig_of(walk->stop));
                if (opposite_walk == ~size_t(0)) throw std::invalid_argument("the joins do not form a single path");
                walk = &walks[opposite_walk];
                if (count + walk->entries.size() > n) throw std::invalid_argument("the joins do not form a single path");
                for (size_t i = walk->entries.size(); i-- > 0;) order[count++] = opposite_end(walk->entries[i]);
                walk->entries.clear();
                next = opposite_walk / 2;
                // The selected simplitig is entered through the end by which the opposite walk left it.
                entry = opposite_walk % 2 == 0 ? selected[next] + n : selected[next];
            } else {
                entry = walk->stop;
            }
            current = next;
        }
        if (count != n) throw std::invalid_argument("the joins do not form a single path");
    }
public:

    /// Return the joins as successors in the overlap graph (see above); vertices without a successor have size_t(-1).
    overlapPath ToOverlapPath(bool complements) const {
        size_t vertices = n_ * (1 + complements);
        overlapPath path{std::vector<size_t>(vertices, size_t(-1)), std::vector<unsigned char>(vertices, FREE)};
        for (size_t vertex = 0; vertex < vertices; ++vertex) {
            size_t end = opposite(vertex);
            if (is_free(end)) continue;
            path.first[vertex] = partner(end);
            path.second[vertex] = overlaps_[end];
        }
        return path;
    }
};


namespace greedy_detail {

#pragma pack(push, 1)
/// An unsigned integer of W 64-bit words holding a string of up to 32 * W nucleotides (the last one in the lowest bits).
/// It has no alignment requirements.
template <int W>
struct WideKey {
    /// The most significant word first.
    uint64_t words[W];

    bool operator<(const WideKey &other) const {
        for (int i = 0; i < W; ++i) {
            if (words[i] != other.words[i]) return words[i] < other.words[i];
        }
        return false;
    }
    bool operator==(const WideKey &other) const {
        for (int i = 0; i < W; ++i) {
            if (words[i] != other.words[i]) return false;
        }
        return true;
    }
    bool operator<=(const WideKey &other) const { return !(other < *this); }
};
#pragma pack(pop)

inline uint64_t MaxKey(uint64_t) { return ~0ULL; }
template <int W>
inline WideKey<W> MaxKey(const WideKey<W> &) {
    WideKey<W> key;
    for (int i = 0; i < W; ++i) key.words[i] = ~0ULL;
    return key;
}

/// Return the 64 bits of the key starting at the given bit.
inline uint64_t Extract64(uint64_t key, unsigned bit) { return bit < 64 ? key >> bit : 0; }
template <int W>
inline uint64_t Extract64(const WideKey<W> &key, unsigned bit) {
    unsigned word = bit >> 6, shift = bit & 63;
    if (word >= (unsigned)W) return 0;
    uint64_t result = key.words[W - 1 - word] >> shift;
    if (shift && word + 1 < (unsigned)W) result |= key.words[W - 2 - word] << (64 - shift);
    return result;
}

/// Zero all bits of the key from the given bit on.
inline uint64_t KeepLow(uint64_t key, unsigned bits) { return bits < 64 ? key & ((1ULL << bits) - 1) : key; }
template <int W>
inline WideKey<W> KeepLow(WideKey<W> key, unsigned bits) {
    for (int i = 0; i < W; ++i) {
        unsigned low = 64 * (W - 1 - i);  // The position of the lowest bit of the word.
        if (bits <= low) key.words[i] = 0;
        else if (bits < low + 64) key.words[i] &= (1ULL << (bits - low)) - 1;
    }
    return key;
}

/// The reverse complement of the given number (1 to 32) of nucleotides.
inline uint64_t ReverseComplement64(uint64_t nucleotides, unsigned count) {
    return sequences_detail::reverse_complement(nucleotides) >> (64 - 2 * count);
}

/// The given number of nucleotides at the given position.
template <int W, typename SequencesT>
inline WideKey<W> FetchWide(const SequencesT &sequences, uint64_t position, int length) {
    WideKey<W> key;
    for (int i = 0; i < W; ++i) key.words[i] = 0;
    for (int word = W - 1; length > 0; --word) {
        int count = length < 32 ? length : 32;
        key.words[word] = sequences.get64(position + length - count, count);
        length -= count;
    }
    return key;
}

/// The reverse complement of the given number of nucleotides at the given position.
template <int W, typename SequencesT>
inline WideKey<W> FetchWideReverseComplement(const SequencesT &sequences, uint64_t position, int length) {
    WideKey<W> key;
    for (int i = 0; i < W; ++i) key.words[i] = 0;
    int done = 0;
    for (int word = W - 1; done < length; --word) {
        int count = length - done < 32 ? length - done : 32;
        key.words[word] = ReverseComplement64(sequences.get64(position + done, count), count);
        done += count;
    }
    return key;
}

#pragma pack(push, 1)
/// A prefix or a suffix of a simplitig together with the end of the simplitig where it is.
template <typename KeyT, typename IdT>
struct Entry {
    KeyT key;
    IdT id;
};
#pragma pack(pop)

template <typename E>
inline void InsertionSort(E *entries, size_t count) {
    for (size_t i = 1; i < count; ++i) {
        E entry = entries[i];
        size_t j = i;
        for (; j > 0 && entry.key < entries[j - 1].key; --j) entries[j] = entries[j - 1];
        entries[j] = entry;
    }
}

/// Sort the entries by the bits of their keys from low_bit up to high_bit - 1, assuming that all higher bits are equal.
/// The buffer is a working space which is enlarged as needed up to MAX_BUFFER_BYTES (each thread has its own).
///
/// Larger inputs are first split in place by eight bits (as in American flag sort). Otherwise, the entries are sorted by
/// about as many of the highest bits as needed to distinguish them using two passes of LSD radix sort through the
/// buffer, and then the groups of entries equal in these bits are sorted by the remaining bits.
template <typename E>
void RadixSort(E *entries, size_t count, int high_bit, int low_bit, RawVector<E> &buffer,
               const size_t MAX_BUFFER_BYTES = KMERCAMEL_GREEDY_SORT_BUFFER_BYTES) {
    constexpr size_t SMALL = KMERCAMEL_GREEDY_SORT_SMALL;
    constexpr size_t MAX_DIGIT_BITS = 12;
    for (;;) {
        if (count <= SMALL || high_bit <= low_bit) {
            InsertionSort(entries, count);
            return;
        }
        if (count * sizeof(E) <= MAX_BUFFER_BYTES) break;
        // Split by the highest eight bits in place.
        const int shift = std::max(high_bit - 8, low_bit);
        const unsigned mask = (1u << (high_bit - shift)) - 1;
        size_t starts[257] = {}, positions[256];
        for (size_t i = 0; i < count; ++i) ++starts[(Extract64(entries[i].key, shift) & mask) + 1];
        for (int digit = 0; digit < 256; ++digit) {
            starts[digit + 1] += starts[digit];
            positions[digit] = starts[digit];
        }
        for (int digit = 0; digit < 256; ++digit) {
            while (positions[digit] < starts[digit + 1]) {
                E entry = entries[positions[digit]];
                unsigned entry_digit = Extract64(entry.key, shift) & mask;
                while (entry_digit != (unsigned)digit) {
                    std::swap(entry, entries[positions[entry_digit]++]);
                    entry_digit = Extract64(entry.key, shift) & mask;
                }
                entries[positions[digit]++] = entry;
            }
        }
        // Continue with the largest part here in order to bound the depth of the recursion.
        int largest = 0;
        for (int digit = 1; digit < 256; ++digit) {
            if (starts[digit + 1] - starts[digit] > starts[largest + 1] - starts[largest]) largest = digit;
        }
        for (int digit = 0; digit < 256; ++digit) {
            if (digit != largest && starts[digit + 1] - starts[digit] > 1) {
                RadixSort(entries + starts[digit], starts[digit + 1] - starts[digit], shift, low_bit, buffer, MAX_BUFFER_BYTES);
            }
        }
        entries += starts[largest];
        count = starts[largest + 1] - starts[largest];
        high_bit = shift;
    }

    // The number of bits for the two passes: enough for having about one entry per eight values of these bits
    // if the entries are distributed uniformly.
    int bits = 3;
    while (bits < 2 * (int)MAX_DIGIT_BITS && (count >> (bits - 3)) > 1) ++bits;
    bits = std::min(bits, high_bit - low_bit);
    const int high_width = bits - bits / 2, low_width = bits / 2;
    const int high_shift = high_bit - high_width, low_shift = high_shift - low_width;
    const unsigned high_mask = (1u << high_width) - 1, low_mask = (1u << low_width) - 1;
    if (buffer.size() < count) {
        buffer.clear();
        buffer.resize(count);
    }
    E *other = buffer.data();
    uint32_t high_positions[(1 << MAX_DIGIT_BITS) + 1], low_positions[(1 << MAX_DIGIT_BITS) + 1];
    std::memset(high_positions, 0, (high_mask + 2) * sizeof(uint32_t));
    std::memset(low_positions, 0, (low_mask + 2) * sizeof(uint32_t));
    for (size_t i = 0; i < count; ++i) {
        ++high_positions[(Extract64(entries[i].key, high_shift) & high_mask) + 1];
        ++low_positions[(Extract64(entries[i].key, low_shift) & low_mask) + 1];
    }
    for (unsigned digit = 0; digit <= high_mask; ++digit) high_positions[digit + 1] += high_positions[digit];
    for (unsigned digit = 0; digit <= low_mask; ++digit) low_positions[digit + 1] += low_positions[digit];
    for (size_t i = 0; i < count; ++i) other[low_positions[Extract64(entries[i].key, low_shift) & low_mask]++] = entries[i];
    for (size_t i = 0; i < count; ++i) entries[high_positions[Extract64(other[i].key, high_shift) & high_mask]++] = other[i];
    if (low_shift <= low_bit) return;
    // Sort the groups of entries with the same bits from low_shift on by the remaining bits.
    for (size_t begin = 0; begin < count;) {
        const uint64_t group = Extract64(entries[begin].key, low_shift) & ((uint64_t(1) << bits) - 1);
        size_t end = begin + 1;
        while (end < count && (Extract64(entries[end].key, low_shift) & ((uint64_t(1) << bits) - 1)) == group) ++end;
        if (end - begin > SMALL) RadixSort(entries + begin, end - begin, low_shift, low_bit, buffer, MAX_BUFFER_BYTES);
        else if (end - begin > 1) InsertionSort(entries + begin, end - begin);
        begin = end;
    }
}

/// The parameters of the computation which may be changed, e.g., in tests, so that also small inputs are split
/// into blocks and among threads.
struct GreedyParameters {
    /// The number of 64-bit suffixes in a block of a list.
    size_t block_entries = KMERCAMEL_GREEDY_BLOCK_ENTRIES;
    /// The minimum number of entries of the lists in a part processed by one thread, and the number of such parts
    /// per thread (the parts take different times, so there are more of them than threads).
    size_t part_min_entries = size_t(1) << 15;
    size_t parts_per_thread = 4;
    /// The minimum number of simplitigs per thread for creating the lists by several threads.
    size_t build_min_sequences = size_t(1) << 13;
    /// The simplitigs computed from k-mers (see global_sparse.h) are first written to parts with at most this many
    /// nucleotides and sequences.
    uint64_t simplitig_part_nucleotides = uint64_t(1) << 22;
    size_t simplitig_part_sequences = size_t(1) << 16;
};
inline GreedyParameters &GreedyParams() {
    static GreedyParameters parameters;
    return parameters;
}

/// Blocks of entries of a fixed size, from which the lists of suffixes are built.
/// The blocks are recycled so that a list can be rewritten using only a few additional blocks.
/// Blocks may be taken and returned by several threads at once.
template <typename E>
class BlockPool {
    const size_t block_entries_;
    std::mutex mutex_;
    std::vector<E *> free_;
    std::vector<void *> allocations_;
public:
    explicit BlockPool(size_t block_entries) : block_entries_(block_entries) {}
    BlockPool(const BlockPool &) = delete;
    BlockPool &operator=(const BlockPool &) = delete;
    ~BlockPool() {
        for (void *allocation : allocations_) std::free(allocation);
    }

    size_t block_entries() const { return block_entries_; }

    /// Allocate the given number of blocks placed one after another.
    E *allocate(size_t blocks) {
        void *memory = std::malloc(blocks * block_entries_ * sizeof(E));
        if (memory == nullptr) throw std::bad_alloc();
        AdviseHugePages(memory, blocks * block_entries_ * sizeof(E));
        std::lock_guard<std::mutex> lock(mutex_);
        allocations_.push_back(memory);
        return static_cast<E *>(memory);
    }
    E *get() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (!free_.empty()) {
                E *block = free_.back();
                free_.pop_back();
                return block;
            }
        }
        return allocate(1);
    }
    void put(E *block) {
        std::lock_guard<std::mutex> lock(mutex_);
        free_.push_back(block);
    }
};

/// A list of entries stored in blocks.
template <typename E>
struct Run {
    std::vector<E *> blocks;
    /// The number of entries in each block; no block is empty.
    std::vector<uint32_t> counts;
    size_t count = 0;

    void Add(E *block, size_t entries) {
        blocks.push_back(block);
        counts.push_back(uint32_t(entries));
        count += entries;
    }
};

/// A position in a run: the given entry of the given block; the end of the run is the block behind the last one.
struct RunPosition {
    size_t block = 0, offset = 0;
    bool operator==(const RunPosition &other) const { return block == other.block && offset == other.offset; }
};

/// The computation of the joins of simplitig ends by the greedy algorithm.
///
/// The algorithm goes over the overlap lengths d from k-1 down to 0 and for each d it joins, in an arbitrary order,
/// pairs of ends where the prefix of length d of one end equals the suffix of length d of the other as long as there
/// is such a pair that may be joined. The prefix of a left end consists of the first nucleotides of the simplitig and
/// the prefix of a right end is the reverse complement of its last nucleotides; the suffix of an end is the reverse
/// complement of its prefix. An end may be joined once and neither with itself nor with the other end of the path of
/// simplitigs it is in; in the unidirectional model, moreover, only the prefixes of left ends and the suffixes of right
/// ends are considered. When computing the lower bound, there are no restrictions except that each end is joined once.
///
/// To find the pairs of ends for each d, there is a list of free ends sorted by their prefixes, in which the ends with
/// the same prefix of length d are consecutive for any d, and a list of free ends sorted by their suffixes of length d.
/// The latter is obtained from the list for d+1 by splitting it according to the first nucleotide of the suffixes of
/// length d+1 and merging the resulting four lists. The pairs are then found by going through both lists simultaneously.
/// For k-1 > 32, the lists are processed in the same way but the list of prefixes contains just the first 32
/// nucleotides and the rest is compared using the simplitigs; for d <= 32, 64-bit prefixes and suffixes suffice.
///
/// In the bidirectional model, each pair is present twice: as the prefix of the first end with the suffix of the second,
/// and vice versa. Joined ends are therefore removed from the lists lazily, when they are about to be joined again.
/// For d = k-1, this is avoided by only having ends with canonical prefixes in the first list and ends with canonical
/// suffixes in the second one.
///
/// With more threads, the lists for an overlap length are split by the values of the prefixes and suffixes into parts
/// which are processed at once. Each part has its own entries of the lists, but the ends are shared: in the
/// bidirectional model, an end is in one part by its prefix and in another by its suffix, and joining two ends changes
/// also the other ends of their two paths. Each join therefore first locks the four ends it works with (see TryJoin).
/// The joins selected for an overlap length then depend on the order in which the threads get to them, but they
/// always form a result of the greedy algorithm: each join is valid when it is made, and an end which stays free
/// was compared with every end with the matching prefix, each of which was found joined or to be the other end
/// of the same path, which never changes as long as both ends are free.
template <typename IdT>
class GreedyJoiner {
    typedef Entry<uint64_t, IdT> NarrowEntry;
    static constexpr IdT FREE_BIT = IdT(1) << (8 * sizeof(IdT) - 1);
    /// The link of a free end which is locked by a thread; no end has the number of this value without the bit.
    static constexpr IdT LOCKED = ~IdT(0);
    /// Marks the prefixes and suffixes of ends which are known to be joined.
    static constexpr IdT DEAD = ~IdT(0);
    static constexpr size_t NO_RUN = ~size_t(0);
    /// The number of entries behind the list of prefixes which may be read.
    static constexpr size_t PREFIX_PADDING = 4;
    static constexpr size_t BATCH = KMERCAMEL_GREEDY_BATCH;
    static constexpr size_t QUEUE = KMERCAMEL_GREEDY_QUEUE;
    static constexpr size_t CLEANUP_THRESHOLD = KMERCAMEL_GREEDY_CLEANUP_THRESHOLD;

    const PackedSequences &sequences_;
    const size_t n_;
    /// The maximum overlap length k - 1.
    const int m_;
    const bool complements_;
    const bool lower_bound_;
    /// For a free end, the other end of its path with FREE_BIT set; for a joined end, the end joined to it.
    RawVector<IdT> links_;
    RawVector<uint8_t> overlaps_;
    /// The numbers of free left and right ends.
    size_t free_left_, free_right_;
    /// The free ends sorted by their prefixes; the keys contain the first min(k-1, 32) nucleotides in the top bits.
    /// The list is followed by PREFIX_PADDING more entries.
    RawVector<NarrowEntry> prefixes_;
    size_t prefix_count_ = 0;
    /// The numbers of entries marked as dead in the list of prefixes and in the lists of suffixes.
    size_t prefix_tombstones_ = 0, suffix_tombstones_ = 0;
    /// For the progress reports: the number of joins, twice the length saved by the joins, and the lowest overlap
    /// length for which a report was written.
    size_t join_count_ = 0, saved_twice_ = 0;
    int reported_d_;

    /// What happened in a part of the lists for an overlap length.
    struct LevelCounters {
        size_t joins = 0, saved_twice = 0, joined_left = 0, joined_right = 0, dead_prefixes = 0, dead_suffixes = 0;
    };

    /// A part of the lists for an overlap length which is processed by one thread.
    template <typename SEntry>
    struct LevelPart {
        /// The prefixes of the part.
        size_t prefix_begin = 0, prefix_end = 0;
        /// The entries of each run of suffixes which belong to the part.
        RunPosition begin[4], end[4];
        /// The suffixes for the next overlap length written by the part, by the first nucleotide of the current ones.
        Run<SEntry> output[4];
        LevelCounters counters;
    };

    enum class JoinResult { JOINED, PREFIX_END_JOINED, SUFFIX_END_JOINED, FORBIDDEN };

    bool IsFree(IdT end) const { return links_[end] & FREE_BIT; }

    /// The simplitig of the given end.
    size_t SimplitigOf(IdT end) const { return size_t(end) < n_ ? size_t(end) : size_t(end) - n_; }

    KMERCAMEL_ALWAYS_INLINE void CountJoin(IdT x, IdT y, int overlap, LevelCounters &counters) const {
        ++counters.joins;
        // A join of an end with itself (only when computing the lower bound in the bidirectional model) closes
        // a cycle of the vertex and its reverse complement and so it saves only half of the overlap (see LowerBoundLength).
        counters.saved_twice += size_t(x == y ? 1 : 2) * overlap;
        (size_t(x) < n_ ? counters.joined_left : counters.joined_right) += 1;
        if (x != y) (size_t(y) < n_ ? counters.joined_left : counters.joined_right) += 1;
    }

    // ----- Joining when the ends are accessed by a single thread. -----

    bool MayJoin(IdT x, IdT y) const {
        return lower_bound_ || (x != y && links_[x] != (FREE_BIT | y));
    }

    void Join(IdT x, IdT y, int overlap, LevelCounters &counters) {
        if (!lower_bound_) {
            // Join the paths of the two ends.
            IdT a = links_[x] ^ FREE_BIT, b = links_[y] ^ FREE_BIT;
            links_[a] = FREE_BIT | b;
            links_[b] = FREE_BIT | a;
        }
        links_[x] = y;
        links_[y] = x;
        overlaps_[x] = overlaps_[y] = overlap;
        CountJoin(x, y, overlap, counters);
    }

    // ----- Joining when the ends are accessed by several threads. -----

    static KMERCAMEL_ALWAYS_INLINE IdT LoadLink(const IdT *links, size_t end) {
        return __atomic_load_n(&links[end], __ATOMIC_RELAXED);
    }

    /// Wait for another thread; the count is the number of the previous waits for the same thing.
    static void Backoff(unsigned &count) {
        if (++count < 64) threads_detail::Pause();
        else std::this_thread::yield();
    }

    /// Lock the given ends, whose numbers are increasing, if their links are the expected ones (which must not be
    /// LOCKED); otherwise, lock none of them and return false.
    /// The ends are always locked in the order of their numbers, and a thread waits for an end locked by another
    /// thread only while holding ends with lower numbers, so the threads cannot wait for each other in a cycle.
    static bool LockEnds(IdT *links, const IdT *ends, const IdT *expected, int count) {
        for (int locked = 0; locked < count; ++locked) {
            unsigned waits = 0;
            for (;;) {
                IdT current = expected[locked];
                if (__atomic_compare_exchange_n(&links[ends[locked]], &current, LOCKED, false,
                                                __ATOMIC_ACQUIRE, __ATOMIC_RELAXED)) break;
                if (current != LOCKED) {
                    // The link has changed, so the expected links do not describe the current paths.
                    for (int i = 0; i < locked; ++i) __atomic_store_n(&links[ends[i]], expected[i], __ATOMIC_RELEASE);
                    return false;
                }
                Backoff(waits);
            }
        }
        return true;
    }

    /// Join the end x by its prefix with the end y by its suffix if both ends are free and may be joined.
    ///
    /// The link of a free end tells which end is the other end of its path, and it changes when that other end is
    /// joined. A join therefore locks both joined ends and the other ends of their two paths (by replacing their
    /// links with LOCKED) after reading the links without locking; the locking succeeds only if the links are still
    /// the same, in which case they describe the two paths correctly. When computing the lower bound, the paths do
    /// not matter and only the two joined ends are locked.
    /// The result FORBIDDEN means that the ends were the two ends of the same path (or the same end) at some moment;
    /// it stays so as long as both are free.
    JoinResult TryJoin(IdT x, IdT y, int overlap, LevelCounters &counters) {
        IdT *const links = links_.data();
        unsigned waits = 0;
        for (;;) {
            const IdT x_link = LoadLink(links, x);
            if (!(x_link & FREE_BIT)) return JoinResult::PREFIX_END_JOINED;
            const IdT y_link = LoadLink(links, y);
            if (!(y_link & FREE_BIT)) return JoinResult::SUFFIX_END_JOINED;
            if (x_link == LOCKED || y_link == LOCKED) {
                // Another thread is working with one of the ends; wait for what it does.
                Backoff(waits);
                continue;
            }
            if (lower_bound_) {
                IdT ends[2] = {std::min(x, y), std::max(x, y)};
                IdT expected[2] = {x < y ? x_link : y_link, x < y ? y_link : x_link};
                if (!LockEnds(links, ends, expected, x == y ? 1 : 2)) continue;
                overlaps_[x] = overlaps_[y] = overlap;
                __atomic_store_n(&links[x], y, __ATOMIC_RELEASE);
                __atomic_store_n(&links[y], x, __ATOMIC_RELEASE);
                CountJoin(x, y, overlap, counters);
                return JoinResult::JOINED;
            }
            if (x == y) return JoinResult::FORBIDDEN;
            const IdT a = x_link ^ FREE_BIT, b = y_link ^ FREE_BIT;
            if (a == y) return JoinResult::FORBIDDEN;
            if (b == x || a == b) {
                // The two links were read at different moments and do not fit together; read them again.
                Backoff(waits);
                continue;
            }
            IdT ends[4] = {x, y, a, b};
            IdT expected[4] = {x_link, y_link, IdT(FREE_BIT | x), IdT(FREE_BIT | y)};
            // Sort the four ends by a sorting network.
            auto order = [&](int i, int j) {
                if (ends[j] < ends[i]) {
                    std::swap(ends[i], ends[j]);
                    std::swap(expected[i], expected[j]);
                }
            };
            order(0, 1);
            order(2, 3);
            order(0, 2);
            order(1, 3);
            order(1, 2);
            if (!LockEnds(links, ends, expected, 4)) continue;
            overlaps_[x] = overlaps_[y] = overlap;
            // Writing the new links also unlocks the ends.
            __atomic_store_n(&links[x], y, __ATOMIC_RELEASE);
            __atomic_store_n(&links[y], x, __ATOMIC_RELEASE);
            __atomic_store_n(&links[a], IdT(FREE_BIT | b), __ATOMIC_RELEASE);
            __atomic_store_n(&links[b], IdT(FREE_BIT | a), __ATOMIC_RELEASE);
            CountJoin(x, y, overlap, counters);
            return JoinResult::JOINED;
        }
    }

    /// Write the progress reports for the overlap lengths down to d which have not been reported yet.
    /// (A join of two ends represents one join of sequences, also in the bidirectional model.)
    /// When computing the lower bound, the total length is that of the partial cycle cover, which ends up
    /// being the lower bound.
    void ReportProgress(int d) {
        const size_t total_length = (2 * sequences_.total_length() - saved_twice_) / 2;
        for (; reported_d_ > d; ) {
            --reported_d_;
            std::string remaining = lower_bound_
                    ? std::to_string(free_left_ + free_right_) + " free ends remain"
                    : std::to_string(n_ - join_count_) + " sequences remain";
            WriteLog(std::to_string(reported_d_) + "-overlaps finished, " + remaining + ", total length " +
                     std::to_string(total_length) + ".");
        }
    }

    /// The numbers of ends which should be in the list of prefixes and in the list of suffixes.
    size_t LivePrefixes() const { return complements_ ? free_left_ + free_right_ : free_left_; }
    size_t LiveSuffixes() const { return complements_ ? free_left_ + free_right_ : free_right_; }

    /// The prefix of length d of the given end.
    template <int W>
    WideKey<W> WidePrefix(IdT end, int d) const {
        if (size_t(end) < n_) return FetchWide<W>(sequences_, sequences_.offset(end), d);
        size_t index = size_t(end) - n_;
        return FetchWideReverseComplement<W>(sequences_, sequences_.offset(index) + sequences_.length(index) - d, d);
    }

    template <typename E>
    static size_t TotalCount(const std::vector<Run<E>> &runs) {
        size_t total = 0;
        for (const auto &run : runs) total += run.count;
        return total;
    }

    /// Turn the first count entries of the consecutive blocks into a run.
    template <typename E>
    static Run<E> MakeRun(E *entries, size_t count, size_t blocks, BlockPool<E> &pool) {
        Run<E> run;
        const size_t block_entries = pool.block_entries();
        for (size_t i = 0; i < blocks; ++i) {
            if (i * block_entries < count) run.Add(entries + i * block_entries, std::min(block_entries, count - i * block_entries));
            else pool.put(entries + i * block_entries);
        }
        return run;
    }

    /// Return the position of the first entry of the sorted run for which the probe of its key is at least the boundary.
    template <typename E, typename ProbeF>
    static RunPosition RunLowerBound(const Run<E> &run, uint64_t boundary, ProbeF &&probe) {
        size_t low = 0, high = run.blocks.size();
        // The first block whose last entry is not below the boundary.
        while (low < high) {
            size_t middle = (low + high) / 2;
            if (probe(run.blocks[middle][run.counts[middle] - 1].key) < boundary) low = middle + 1;
            else high = middle;
        }
        RunPosition position;
        position.block = low;
        if (low == run.blocks.size()) return position;
        size_t first = 0, last = run.counts[low];
        while (first < last) {
            size_t middle = (first + last) / 2;
            if (probe(run.blocks[low][middle].key) < boundary) first = middle + 1;
            else last = middle;
        }
        position.offset = first;
        return position;
    }

    /// Return increasing values which split the prefixes and the suffixes, compared by their probes, into at most
    /// the given number of parts with similar numbers of entries.
    template <typename SEntry, typename PrefixProbeF, typename SuffixProbeF>
    std::vector<uint64_t> PartBoundaries(const std::vector<Run<SEntry>> &runs, size_t parts,
                                         PrefixProbeF &&prefix_probe, SuffixProbeF &&suffix_probe) const {
        // The boundaries are selected from a sample of the entries taken at regular distances.
        constexpr size_t OVERSAMPLING = 32;
        const size_t entries = prefix_count_ + TotalCount(runs);
        std::vector<uint64_t> samples, boundaries;
        if (entries == 0) return boundaries;
        const size_t wanted = OVERSAMPLING * parts;
        const NarrowEntry *P = prefixes_.data();
        const size_t from_prefixes = size_t((unsigned __int128)wanted * prefix_count_ / entries);
        for (size_t j = 0; j < from_prefixes; ++j) {
            samples.push_back(prefix_probe(P[size_t((unsigned __int128)(2 * j + 1) * prefix_count_ / (2 * from_prefixes))].key));
        }
        for (const Run<SEntry> &run : runs) {
            const size_t from_run = size_t((unsigned __int128)wanted * run.count / entries);
            size_t block = 0, before = 0;
            for (size_t j = 0; j < from_run; ++j) {
                const size_t rank = size_t((unsigned __int128)(2 * j + 1) * run.count / (2 * from_run));
                while (before + run.counts[block] <= rank) before += run.counts[block++];
                samples.push_back(suffix_probe(run.blocks[block][rank - before].key));
            }
        }
        if (samples.empty()) return boundaries;
        std::sort(samples.begin(), samples.end());
        for (size_t i = 1; i < parts; ++i) {
            const uint64_t boundary = samples[i * samples.size() / parts];
            if (boundary != 0 && (boundaries.empty() || boundaries.back() < boundary)) boundaries.push_back(boundary);
        }
        return boundaries;
    }

    /// Join the ends with overlap d using the given part of the lists.
    /// The runs of suffixes must be sorted by the suffixes of length d and together contain the suffixes of all free
    /// ends which may be joined by their suffix (and possibly also of some joined ends).
    /// If keep_suffixes, the suffixes of the part are written, as four runs for the overlap d - 1, to its output.
    /// The prefixes and suffixes of the ends which are found to be joined are not removed but just marked as dead;
    /// dead suffixes are removed in the next pass and dead prefixes by CleanupIfNeeded.
    /// The blocks of the runs are returned to the pool by the last part which has used them (users[r][b] is
    /// the number of the parts which have not finished the block b of the run r).
    /// CONCURRENT tells whether other parts are being processed at the same time.
    template <typename SEntry, bool CONCURRENT>
    void ProcessPart(const int d, const std::vector<Run<SEntry>> &runs, uint32_t *const *users, BlockPool<SEntry> &pool,
                     const bool keep_suffixes, LevelPart<SEntry> &part) {
        typedef decltype(SEntry::key) SKey;
        constexpr bool wide = !std::is_same<SKey, uint64_t>::value;
        const size_t block_entries = pool.block_entries();
        NarrowEntry *const P = prefixes_.data();
        const size_t pn = part.prefix_end;
        IdT *const links = links_.data();
        uint8_t *const overlaps = overlaps_.data();
        // (Kept here and not in the part, so that the threads do not write close to each other.)
        LevelCounters counters;
        // The link of an end; with other threads working, it may change at any time.
        auto link = [links](size_t end) -> IdT {
            if constexpr (CONCURRENT) return LoadLink(links, end);
            else return links[end];
        };

        // The part of the prefix and of the suffix of length d which are compared first, called their probes.
        // If wide, these are the first 32 nucleotides, otherwise everything. As the prefixes are stored in the top
        // bits of the keys, the probe of a suffix is moved to the top bits; the keys of the prefixes with this probe
        // are then those from this value up to probe_span more.
        const unsigned probe_shift = (wide || d == 0) ? 0 : 64 - 2 * d;
        const uint64_t probe_span = wide ? 0 : d == 0 ? ~uint64_t(0) : (uint64_t(1) << probe_shift) - 1;
        auto suffix_probe = [d, probe_shift](const SKey &key) -> uint64_t {
            // (The capture is used in both cases so that it is not reported as unused by some compilers.)
            if constexpr (wide) { (void)probe_shift; return Extract64(key, 2 * d - 64); }
            else return d == 0 ? 0 : key << probe_shift;
        };

        // ----- Merging of the runs of suffixes. -----
        // The keys of up to this number of entries behind the current one of a slot are read when merging.
        constexpr size_t MERGE_LOOKAHEAD = 2;
        // Entries larger than all suffixes.
        SEntry sentinels[1 + MERGE_LOOKAHEAD];
        for (SEntry &sentinel : sentinels) {
            sentinel.key = MaxKey(SKey());
            sentinel.id = DEAD;
        }
        // The slots from active on contain the sentinels.
        int active = 0;
        SEntry *cursor[4], *block_end[4];
        size_t slot_run[4], slot_block[4];
        // Start reading the current block of the slot.
        auto open_block = [&](int slot) {
            const size_t r = slot_run[slot], block = slot_block[slot];
            cursor[slot] = runs[r].blocks[block] + (block == part.begin[r].block ? part.begin[r].offset : 0);
            block_end[slot] = runs[r].blocks[block] + (block == part.end[r].block ? part.end[r].offset : runs[r].counts[block]);
        };
        for (size_t r = 0; r < runs.size(); ++r) {
            if (part.begin[r] == part.end[r]) continue;
            slot_run[active] = r;
            slot_block[active] = part.begin[r].block;
            open_block(active);
            ++active;
        }
        for (int slot = active; slot < 4; ++slot) cursor[slot] = block_end[slot] = sentinels;
        SKey batch_key[BATCH];
        IdT batch_id[BATCH];

        // ----- The output runs of suffixes. -----
        // The place for the next suffix, the block it is in, and the first nucleotide of the suffixes of the block.
        SEntry *out = nullptr, *out_begin = nullptr, *out_end = nullptr;
        int out_char = 0;
        auto close_output_block = [&]() {
            if (out_begin != nullptr) {
                if (out != out_begin) part.output[out_char].Add(out_begin, out - out_begin);
                else pool.put(out_begin);
            }
            out = out_begin = out_end = nullptr;
        };

        // ----- Joining. -----
        // The suffixes for which there are prefixes with the same probe wait in a queue so that the ends that may
        // get joined can be brought to the cache.
        struct Candidate {
            SKey key;
            IdT end;
            /// Where the suffix was written.
            SEntry *place;
            /// The position of the first prefix with the same probe.
            size_t run;
            /// The position of the prefix which was prefetched for this suffix.
            size_t prefix;
        };
        Candidate queue[QUEUE];
        size_t queue_head = 0, queue_tail = 0;
        // The run of prefixes with the same probe which is being processed, the next prefix of it,
        // and up to three free ends from it which were not joined yet.
        struct Prefix {
            size_t position;
            IdT end;
        };
        size_t current_run = NO_RUN, run_cursor = 0;
        uint64_t run_probe = 0;
        Prefix window[3];
        int window_size = 0;
        // If wide, the suffix of the group of prefixes and suffixes within the run which is being processed.
        SKey group_key = sentinels[0].key;
        bool have_group = false, group_exhausted = false;

        // Remove the prefix at the given place of the window, whose end is joined.
        auto drop_from_window = [&](int i) {
            P[window[i].position].id = DEAD;
            ++counters.dead_prefixes;
            window[i] = window[--window_size];
        };
        // Move the next free end with the prefix equal to the suffix being processed to the window.
        auto fetch_candidate = [&]() -> bool {
            if constexpr (wide) {
                while (!group_exhausted && run_cursor < pn && P[run_cursor].key - run_probe <= probe_span) {
                    const IdT end = P[run_cursor].id;
                    if (end == DEAD) {
                        ++run_cursor;
                        continue;
                    }
                    const SKey prefix = WidePrefix<sizeof(SKey) / 8>(end, d);
                    if (prefix < group_key) {
                        // A prefix without a matching suffix.
                        ++run_cursor;
                        continue;
                    }
                    if (!(prefix == group_key)) break;
                    const size_t position = run_cursor++;
                    if (link(end) & FREE_BIT) {
                        window[window_size].position = position;
                        window[window_size++].end = end;
                        return true;
                    }
                    P[position].id = DEAD;
                    ++counters.dead_prefixes;
                }
                group_exhausted = true;
                return false;
            } else {
                while (run_cursor < pn && P[run_cursor].key - run_probe <= probe_span) {
                    const size_t position = run_cursor++;
                    const IdT end = P[position].id;
                    if (end == DEAD) continue;
                    if (link(end) & FREE_BIT) {
                        window[window_size].position = position;
                        window[window_size++].end = end;
                        return true;
                    }
                    P[position].id = DEAD;
                    ++counters.dead_prefixes;
                }
                return false;
            }
        };
        // Try to join the end of the suffix with an end of a prefix from its run.
        auto resolve = [&](const Candidate &candidate) {
            const IdT y = candidate.end;
            if (candidate.run != current_run) {
                current_run = run_cursor = candidate.run;
                run_probe = suffix_probe(candidate.key);
                window_size = 0;
                have_group = false;
            }
            if constexpr (wide) {
                if (!have_group || !(candidate.key == group_key)) {
                    group_key = candidate.key;
                    have_group = true;
                    group_exhausted = false;
                    window_size = 0;
                }
            }
            for (;;) {
                // Ends in the window might have been joined in the meantime.
                for (int i = 0; i < window_size;) {
                    if (link(window[i].end) & FREE_BIT) ++i;
                    else drop_from_window(i);
                }
                // Without a prefix, the suffix stays as it is (even if its end is already joined).
                if (window_size == 0 && !fetch_candidate()) return;
                bool joined = !(link(y) & FREE_BIT);
                if constexpr (CONCURRENT) {
                    for (int i = 0; i < window_size && !joined;) {
                        switch (TryJoin(window[i].end, y, d, counters)) {
                            case JoinResult::JOINED:
                                drop_from_window(i);
                                joined = true;
                                break;
                            case JoinResult::SUFFIX_END_JOINED:
                                joined = true;
                                break;
                            case JoinResult::PREFIX_END_JOINED:
                                drop_from_window(i);
                                break;
                            case JoinResult::FORBIDDEN:
                                ++i;
                                break;
                        }
                    }
                } else {
                    for (int i = 0; i < window_size && !joined; ++i) {
                        if (MayJoin(window[i].end, y)) {
                            Join(window[i].end, y, d, counters);
                            drop_from_window(i);
                            joined = true;
                        }
                    }
                }
                if (joined) {
                    if (candidate.place != nullptr) {
                        candidate.place->id = DEAD;
                        ++counters.dead_suffixes;
                    }
                    return;
                }
                // There are at most two free ends with which the end y may not be joined (itself and the other end
                // of its path). If there are three such ends in the window, the other end of the path has changed while
                // they were examined, so one of them has been joined and gets removed from the window now.
                if (window_size == 3) {
                    if constexpr (CONCURRENT) continue;
                    else return;
                }
                if (!fetch_candidate()) return;
            }
        };

        // ----- The main loop. -----
        // Constants for writing the suffixes to the output: the position of the first nucleotide of the suffix
        // and the mask of the remaining ones.
        const unsigned lead_shift = d > 0 ? 2 * d - 2 : 0;
        const uint64_t low_mask = (uint64_t(1) << (lead_shift & 63)) - 1;
        size_t detect = part.prefix_begin, last_prefetched_run = NO_RUN, last_prefetched = 0;
        while (active > 0) {
            // Merge a batch of suffixes.
            size_t count = 0;
            while (count < BATCH && active > 0) {
                // The number of entries left in the current block of each slot is at least this number.
                size_t shortest = block_end[0] - cursor[0];
                for (int slot = 1; slot < active; ++slot) {
                    shortest = std::min(shortest, size_t(block_end[slot] - cursor[slot]));
                }
                if (active == 1) {
                    const size_t steps = std::min(BATCH - count, shortest);
                    SEntry *entry = cursor[0];
                    for (size_t i = 0; i < steps; ++i, ++entry) {
                        batch_key[count + i] = entry->key;
                        batch_id[count + i] = entry->id;
                    }
                    cursor[0] = entry;
                    count += steps;
                } else if (shortest <= MERGE_LOOKAHEAD) {
                    // A block is about to end. The loops below read the keys of the entries behind the current ones,
                    // which must not be done behind the end of a block (the entries there may belong to another
                    // thread), so the entries are taken one by one until the block ends.
                    int smallest = 0;
                    for (int slot = 1; slot < active; ++slot) {
                        if (cursor[slot]->key < cursor[smallest]->key) smallest = slot;
                    }
                    batch_key[count] = cursor[smallest]->key;
                    batch_id[count] = cursor[smallest]->id;
                    ++count;
                    ++cursor[smallest];
                } else {
                    const size_t steps = std::min(BATCH - count, shortest - MERGE_LOOKAHEAD);
                    // Which of the slots has the smallest key is unpredictable, so the selection must avoid branches.
                    if constexpr (!wide) {
                        if (2 * d <= 62) {
                            // Each key is combined with the number of its slot into a word; w0 <= w1 <= w2 <= w3 are
                            // the words of the current entries of the slots and following[] of the entries behind them.
                            // Ties are thus resolved in favor of the lower slots, i.e., never of the sentinels.
                            uint64_t following[4];
                            uint64_t w0, w1, w2, w3;
                            {
                                uint64_t words[4];
                                for (int slot = 0; slot < 4; ++slot) {
                                    words[slot] = slot < active ? (cursor[slot]->key << 2) | slot : ~uint64_t(0);
                                    following[slot] = slot < active ? (cursor[slot][1].key << 2) | slot : ~uint64_t(0);
                                }
                                std::sort(words, words + 4);
                                w0 = words[0];
                                w1 = words[1];
                                w2 = words[2];
                                w3 = words[3];
                            }
                            for (size_t i = 0; i < steps; ++i) {
                                const unsigned slot = w0 & 3;
                                SEntry *const winner = cursor[slot];
                                batch_key[count] = w0 >> 2;
                                batch_id[count] = winner->id;
                                ++count;
                                cursor[slot] = winner + 1;
                                // Insert the next word of the slot among the other three.
                                const uint64_t next = following[slot];
                                following[slot] = (winner[2].key << 2) | slot;
                                // (The larger of two words is computed from the smaller one by xor as compilers tend
                                // to turn a pair of a minimum and a maximum into a branch.)
                                const uint64_t low1 = std::min(next, w1), high1 = next ^ w1 ^ low1;
                                const uint64_t low2 = std::min(high1, w2), high2 = high1 ^ w2 ^ low2;
                                const uint64_t low3 = std::min(high2, w3);
                                w0 = low1;
                                w1 = low2;
                                w2 = low3;
                                w3 = high2 ^ w3 ^ low3;
                            }
                        } else {
                            // The keys do not fit into words with the slots; select by masks.
                            uint64_t h0 = cursor[0]->key, h1 = cursor[1]->key, h2 = cursor[2]->key, h3 = cursor[3]->key;
                            for (size_t i = 0; i < steps; ++i) {
                                const uint64_t c01 = 0 - uint64_t(h1 < h0), c23 = 0 - uint64_t(h3 < h2);
                                const uint64_t m01 = h0 ^ ((h0 ^ h1) & c01), m23 = h2 ^ ((h2 ^ h3) & c23);
                                const uint64_t c = 0 - uint64_t(m23 < m01);
                                const uint64_t slot = ((c01 & 1) & ~c) | ((2 | (c23 & 1)) & c);
                                SEntry *const winner = cursor[slot];
                                batch_key[count] = m01 ^ ((m01 ^ m23) & c);
                                batch_id[count] = winner->id;
                                ++count;
                                cursor[slot] = winner + 1;
                                const uint64_t next = winner[1].key;
                                h0 ^= (h0 ^ next) & (~c & ~c01);
                                h1 ^= (h1 ^ next) & (~c & c01);
                                h2 ^= (h2 ^ next) & (c & ~c23);
                                h3 ^= (h3 ^ next) & (c & c23);
                            }
                        }
                    } else {
                        SKey h0 = cursor[0]->key, h1 = cursor[1]->key, h2 = cursor[2]->key, h3 = cursor[3]->key;
                        for (size_t i = 0; i < steps; ++i) {
                            // Ties are resolved in favor of the lower slots, i.e., never of the sentinels.
                            const bool c01 = h1 < h0, c23 = h3 < h2;
                            const SKey &m01 = c01 ? h1 : h0, &m23 = c23 ? h3 : h2;
                            const bool c = m23 < m01;
                            const unsigned slot = c ? 2 + c23 : c01;
                            SEntry *const winner = cursor[slot];
                            batch_key[count] = c ? m23 : m01;
                            batch_id[count] = winner->id;
                            ++count;
                            cursor[slot] = winner + 1;
                            const SKey next = winner[1].key;
                            if (slot == 0) h0 = next;
                            else if (slot == 1) h1 = next;
                            else if (slot == 2) h2 = next;
                            else h3 = next;
                        }
                    }
                }
                // Move to the next blocks.
                for (int slot = 0; slot < active;) {
                    if (cursor[slot] != block_end[slot]) {
                        ++slot;
                        continue;
                    }
                    const size_t r = slot_run[slot], finished = slot_block[slot];
                    bool unused;
                    if constexpr (CONCURRENT) unused = __atomic_sub_fetch(&users[r][finished], 1, __ATOMIC_ACQ_REL) == 0;
                    else unused = --users[r][finished] == 0;
                    if (unused) pool.put(runs[r].blocks[finished]);
                    const RunPosition &end = part.end[r];
                    if (finished + 1 < end.block || (finished + 1 == end.block && end.offset > 0)) {
                        slot_block[slot] = finished + 1;
                        open_block(slot);
                        ++slot;
                    } else {
                        // The run is finished; put the last active one in its place.
                        --active;
                        cursor[slot] = cursor[active];
                        block_end[slot] = block_end[active];
                        slot_run[slot] = slot_run[active];
                        slot_block[slot] = slot_block[active];
                        cursor[active] = block_end[active] = sentinels;
                    }
                }
            }

            // Write the suffixes to the output and find the prefixes with the same probe.
            for (size_t i = 0; i < count;) {
                // The common case is handled by a tight loop working with local variables only. It is left when
                // a suffix has to start a new block of the output or when there is a prefix with the same probe.
                SEntry *place = out;
                size_t position = detect;
                bool found = false;
                for (; i < count; ++i) {
                    const IdT end = batch_id[i];
                    if (end == DEAD) continue;
                    if (keep_suffixes) {
                        if constexpr (wide) {
                            if (place == out_end || int(Extract64(batch_key[i], lead_shift) & 3) != out_char) break;
                            place->key = KeepLow(batch_key[i], lead_shift);
                        } else {
                            if (place == out_end || (batch_key[i] >> lead_shift) != uint64_t(out_char)) break;
                            place->key = batch_key[i] & low_mask;
                        }
                        place->id = end;
                        ++place;
                    }
                    const uint64_t probe = suffix_probe(batch_key[i]);
                    // Skip the smaller prefixes; mostly, there are at most three of them, which is handled without
                    // branches (the prefixes of the part are followed by prefixes larger than any suffix of the part).
                    const bool smaller0 = P[position].key < probe, smaller1 = P[position + 1].key < probe,
                               smaller2 = P[position + 2].key < probe, smaller3 = P[position + 3].key < probe;
                    position += size_t(smaller0) + size_t(smaller1) + size_t(smaller2) + size_t(smaller3);
                    if (smaller3) {
                        while (P[position].key < probe) ++position;
                    }
                    if (P[position].key - probe <= probe_span) {
                        found = true;
                        break;
                    }
                }
                out = place;
                detect = position;
                if (i == count) break;
                const SKey &key = batch_key[i];
                const IdT end = batch_id[i];
                if (!found) {
                    // Start a new block of the output and process the suffix again.
                    close_output_block();
                    out_char = int(Extract64(key, lead_shift) & 3);
                    out = out_begin = pool.get();
                    out_end = out + block_entries;
                    continue;
                }
                ++i;
                const uint64_t probe = suffix_probe(key);
                // Dead prefixes at the beginning of the run can be skipped also for the following suffixes.
                // (The prefixes behind the part belong to other threads, so only their keys may be read.)
                while (detect < pn && P[detect].key - probe <= probe_span && P[detect].id == DEAD) ++detect;
                if (detect >= pn || P[detect].key - probe > probe_span) continue;

                if (queue_tail - queue_head == QUEUE) resolve(queue[queue_head++ % QUEUE]);
                Candidate &candidate = queue[queue_tail % QUEUE];
                candidate.key = key;
                candidate.end = end;
                candidate.place = keep_suffixes ? out - 1 : nullptr;
                candidate.run = detect;
                KMERCAMEL_PREFETCH_WRITE(&links[end]);
                KMERCAMEL_PREFETCH_WRITE(&overlaps[end]);
                // The suffix is most likely joined with one of the first prefixes of the run which were not prefetched
                // for the previous suffixes with the same probe.
                if (detect != last_prefetched_run) {
                    last_prefetched_run = last_prefetched = detect;
                } else if (last_prefetched + 1 < pn) {
                    ++last_prefetched;
                }
                candidate.prefix = last_prefetched;
                const IdT prefetched_end = P[last_prefetched].id;
                if (prefetched_end != DEAD) {
                    KMERCAMEL_PREFETCH_WRITE(&links[prefetched_end]);
                    KMERCAMEL_PREFETCH_WRITE(&overlaps[prefetched_end]);
                    // If wide, the rest of the prefix is read from the simplitig.
                    if constexpr (wide) sequences_.prefetch_position(SimplitigOf(prefetched_end));
                }
                if (queue_tail - queue_head >= QUEUE / 2) {
                    // What was prefetched for the suffix in the middle of the queue should be in the cache by now;
                    // fetch the other ends of the paths of the two ends and, if wide, the simplitig of the prefix.
                    // (The link of a locked end gives a place behind the links, where prefetching does nothing.)
                    const Candidate &middle = queue[(queue_tail - QUEUE / 2) % QUEUE];
                    const IdT prefix_end = P[middle.prefix].id;
                    if (!lower_bound_) {
                        KMERCAMEL_PREFETCH_WRITE(&links[link(middle.end) & ~FREE_BIT]);
                        if (prefix_end != DEAD) KMERCAMEL_PREFETCH_WRITE(&links[link(prefix_end) & ~FREE_BIT]);
                    }
                    if constexpr (wide) {
                        if (prefix_end != DEAD) sequences_.prefetch(SimplitigOf(prefix_end));
                    }
                }
                ++queue_tail;
            }
        }
        while (queue_head != queue_tail) resolve(queue[queue_head++ % QUEUE]);
        close_output_block();
        part.counters = counters;
    }

    /// Join the ends with overlap d.
    /// The runs of suffixes must be sorted by the suffixes of length d and together contain the suffixes of all free
    /// ends which may be joined by their suffix (and possibly also of some joined ends).
    /// If keep_suffixes, they are replaced by four runs for the overlap d - 1; otherwise, they are just removed.
    /// With more threads, the lists are split into parts by the values of the prefixes and suffixes.
    template <typename SEntry>
    void LevelPass(const int d, std::vector<Run<SEntry>> &runs, BlockPool<SEntry> &pool, const bool keep_suffixes) {
        typedef decltype(SEntry::key) SKey;
        constexpr bool wide = !std::is_same<SKey, uint64_t>::value;
        NarrowEntry *const P = prefixes_.data();
        const size_t pn = prefix_count_;
#ifdef KMERCAMEL_GREEDY_STATS
        auto stats_start = KMERCAMEL_STATS_NOW();
        const size_t stats_suffixes = TotalCount(runs), stats_free = free_left_ + free_right_;
#endif
        // The list of prefixes is followed by prefixes larger than all suffixes.
        for (size_t i = pn; i < pn + PREFIX_PADDING; ++i) {
            P[i].key = ~0ULL;
            P[i].id = DEAD;
        }

        // The probes of the prefixes and suffixes (see ProcessPart), by which the lists are split.
        const unsigned probe_shift = (wide || d == 0) ? 0 : 64 - 2 * d;
        const uint64_t probe_span = wide ? 0 : d == 0 ? ~uint64_t(0) : (uint64_t(1) << probe_shift) - 1;
        auto suffix_probe = [d, probe_shift](const SKey &key) -> uint64_t {
            // (The capture is used in both cases so that it is not reported as unused by some compilers.)
            if constexpr (wide) { (void)probe_shift; return Extract64(key, 2 * d - 64); }
            else return d == 0 ? 0 : key << probe_shift;
        };
        auto prefix_probe = [probe_span](uint64_t key) -> uint64_t { (void)probe_span; return key & ~probe_span; };
        const GreedyParameters &parameters = GreedyParams();
        size_t wanted_parts = 1;
        if (Threads() > 1 && d > 0) {
            wanted_parts = std::min(size_t(Threads()) * std::max<size_t>(parameters.parts_per_thread, 1),
                                    (pn + TotalCount(runs)) / std::max<size_t>(parameters.part_min_entries, 1));
        }
        std::vector<uint64_t> boundaries;
        if (wanted_parts > 1) boundaries = PartBoundaries(runs, wanted_parts, prefix_probe, suffix_probe);
        std::vector<LevelPart<SEntry>> parts(boundaries.size() + 1);
        for (size_t p = 0; p < parts.size(); ++p) {
            LevelPart<SEntry> &part = parts[p];
            if (p > 0) {
                part.prefix_begin = parts[p - 1].prefix_end;
                for (size_t r = 0; r < runs.size(); ++r) part.begin[r] = parts[p - 1].end[r];
            }
            if (p + 1 == parts.size()) {
                part.prefix_end = pn;
                for (size_t r = 0; r < runs.size(); ++r) part.end[r].block = runs[r].blocks.size();
            } else {
                const uint64_t boundary = boundaries[p];
                part.prefix_end = std::lower_bound(P, P + pn, boundary, [](const NarrowEntry &entry, uint64_t value) {
                    return entry.key < value;
                }) - P;
                for (size_t r = 0; r < runs.size(); ++r) part.end[r] = RunLowerBound(runs[r], boundary, suffix_probe);
            }
        }
        // The numbers of the parts using each block of the runs.
        std::vector<RawVector<uint32_t>> users(runs.size());
        uint32_t *user_pointers[4] = {nullptr, nullptr, nullptr, nullptr};
        for (size_t r = 0; r < runs.size(); ++r) {
            users[r].resize(runs[r].blocks.size());
            if (!runs[r].blocks.empty()) std::memset(users[r].data(), 0, runs[r].blocks.size() * sizeof(uint32_t));
            user_pointers[r] = users[r].data();
            for (const LevelPart<SEntry> &part : parts) {
                if (part.begin[r] == part.end[r]) continue;
                const size_t last = part.end[r].offset > 0 ? part.end[r].block : part.end[r].block - 1;
                for (size_t block = part.begin[r].block; block <= last; ++block) ++users[r][block];
            }
        }

        if (parts.size() == 1) {
            ProcessPart<SEntry, false>(d, runs, user_pointers, pool, keep_suffixes, parts[0]);
        } else {
            ParallelFor(parts.size(), [&](size_t p, int) {
                ProcessPart<SEntry, true>(d, runs, user_pointers, pool, keep_suffixes, parts[p]);
            });
        }

        // Put the results of the parts together.
        std::vector<Run<SEntry>> output(4);
        size_t dead_suffixes = 0;
        for (LevelPart<SEntry> &part : parts) {
            for (int c = 0; c < 4; ++c) {
                Run<SEntry> &from = part.output[c];
                output[c].blocks.insert(output[c].blocks.end(), from.blocks.begin(), from.blocks.end());
                output[c].counts.insert(output[c].counts.end(), from.counts.begin(), from.counts.end());
                output[c].count += from.count;
            }
            join_count_ += part.counters.joins;
            saved_twice_ += part.counters.saved_twice;
            free_left_ -= part.counters.joined_left;
            free_right_ -= part.counters.joined_right;
            prefix_tombstones_ += part.counters.dead_prefixes;
            dead_suffixes += part.counters.dead_suffixes;
        }
        suffix_tombstones_ = dead_suffixes;

        if (keep_suffixes) runs = std::move(output);
        else runs.clear();
#ifdef KMERCAMEL_GREEDY_STATS
        std::cerr << "  level d=" << d << (wide ? " (wide)" : "") << ": " << pn << " prefixes (" << prefix_tombstones_
                  << " dead), suffixes " << stats_suffixes << " -> " << TotalCount(runs) << " (" << suffix_tombstones_
                  << " dead), joined ends " << stats_free - free_left_ - free_right_ << ", " << parts.size()
                  << " parts, " << KMERCAMEL_STATS_SINCE(stats_start) << " s" << std::endl;
#endif
        ReportProgress(d);
    }

    /// Keep only the prefixes for which keep(entry) holds; the parts of the list are filtered by several threads.
    template <typename KeepF>
    void FilterPrefixes(KeepF &&keep) {
        NarrowEntry *P = prefixes_.data();
        const size_t parts = RangeParts(prefix_count_, Threads(), GreedyParams().part_min_entries);
        std::vector<size_t> begins(parts), kept(parts);
        ParallelRanges(prefix_count_, parts, [&](size_t begin, size_t end, size_t part) {
            begins[part] = begin;
            kept[part] = keep(P, begin, end);
        });
        size_t total = 0;
        for (size_t part = 0; part < parts; ++part) {
            if (begins[part] != total && kept[part]) std::memmove(P + total, P + begins[part], kept[part] * sizeof(NarrowEntry));
            total += kept[part];
        }
        prefix_count_ = total;
        prefix_tombstones_ = 0;
    }

    /// Remove the prefixes marked as dead.
    void CompactPrefixes() {
        FilterPrefixes([](NarrowEntry *P, size_t begin, size_t end) {
            size_t kept = begin;
            for (size_t i = begin; i < end; ++i) {
                if (P[i].id != DEAD) P[kept++] = P[i];
            }
            return kept - begin;
        });
    }

    /// Remove the entries of all ends which are no longer free from the lists.
    template <typename SEntry>
    void Cleanup(std::vector<Run<SEntry>> &runs, BlockPool<SEntry> &pool) {
        const size_t block_entries = pool.block_entries();
        const IdT *links = links_.data();
        FilterPrefixes([links](NarrowEntry *P, size_t begin, size_t end) {
            size_t kept = begin;
            for (size_t i = begin; i < end; ++i) {
                if (i + 16 < end && P[i + 16].id != DEAD) KMERCAMEL_PREFETCH(&links[P[i + 16].id]);
                if (P[i].id != DEAD && (links[P[i].id] & FREE_BIT)) P[kept++] = P[i];
            }
            return kept - begin;
        });
        ParallelFor(runs.size(), [&](size_t r, int) {
            // Rewrite the run in its own blocks.
            Run<SEntry> &run = runs[r];
            size_t written = 0, out_block = 0, out_position = 0;
            for (size_t block = 0; block < run.blocks.size(); ++block) {
                const SEntry *entries = run.blocks[block];
                const size_t count = run.counts[block];
                for (size_t i = 0; i < count; ++i) {
                    if (i + 16 < count && entries[i + 16].id != DEAD) KMERCAMEL_PREFETCH(&links[entries[i + 16].id]);
                    if (entries[i].id == DEAD || !(links[entries[i].id] & FREE_BIT)) continue;
                    if (out_position == block_entries) {
                        ++out_block;
                        out_position = 0;
                    }
                    run.blocks[out_block][out_position++] = entries[i];
                    ++written;
                }
            }
            const size_t used = (written + block_entries - 1) / block_entries;
            while (run.blocks.size() > used) {
                pool.put(run.blocks.back());
                run.blocks.pop_back();
            }
            run.counts.assign(used, uint32_t(block_entries));
            if (used) run.counts.back() = uint32_t(written - (used - 1) * block_entries);
            run.count = written;
        });
        suffix_tombstones_ = 0;
    }

    /// Remove the entries of joined ends from the lists if there are too many of them.
    template <typename SEntry>
    void CleanupIfNeeded(std::vector<Run<SEntry>> &runs, BlockPool<SEntry> &pool) {
        // The entries of joined ends which are not marked as dead (in the bidirectional model, the suffix of an end
        // joined by its prefix and vice versa).
        const size_t unmarked_prefixes = prefix_count_ - prefix_tombstones_ - LivePrefixes();
        const size_t unmarked_suffixes = TotalCount(runs) - suffix_tombstones_ - LiveSuffixes();
        if (unmarked_prefixes > LivePrefixes() + CLEANUP_THRESHOLD || unmarked_suffixes > LiveSuffixes() + CLEANUP_THRESHOLD) {
#ifdef KMERCAMEL_GREEDY_STATS
            auto stats_start = KMERCAMEL_STATS_NOW();
#endif
            Cleanup(runs, pool);
#ifdef KMERCAMEL_GREEDY_STATS
            std::cerr << "  cleanup: " << unmarked_prefixes << " prefixes and " << unmarked_suffixes
                      << " suffixes of joined ends, " << KMERCAMEL_STATS_SINCE(stats_start) << " s" << std::endl;
#endif
        } else if (prefix_tombstones_ > CLEANUP_THRESHOLD && prefix_tombstones_ > prefix_count_ / 8) {
            CompactPrefixes();
        }
    }

    /// The number of parts into which the simplitigs are split for creating the lists by several threads.
    size_t BuildParts() const { return RangeParts(n_, Threads(), GreedyParams().build_min_sequences); }

    /// The maximum size of the working space of a thread for sorting the lists.
    static size_t SortBufferBytes() {
        return std::max<size_t>(KMERCAMEL_GREEDY_SORT_BUFFER_BYTES / size_t(Threads()), size_t(1) << 20);
    }

    /// Given the numbers of the entries of each part (the first index) with each of the 256 values of the highest
    /// bits, replace them by the positions where the entries of the part with these bits start in the list sorted
    /// by these bits and then by the parts. Return the positions where the entries with each value start.
    static std::array<size_t, 257> PartPositions(std::vector<std::array<size_t, 256>> &counts) {
        std::array<size_t, 257> starts;
        size_t total = 0;
        for (int value = 0; value < 256; ++value) {
            starts[value] = total;
            for (auto &part : counts) {
                const size_t count = part[value];
                part[value] = total;
                total += count;
            }
        }
        starts[256] = total;
        return starts;
    }

    /// Call on_prefix(key, end, used) and on_suffix(key, end, used) for the 64-bit prefixes and suffixes of length d
    /// of the ends of the simplitigs from begin to end - 1 with a free end. Only the calls with used set are for the
    /// prefixes and suffixes which should be in the lists (the others are there to avoid branches depending on the
    /// nucleotides): these are those of the free ends and, if canonical, only those which are not larger than their
    /// reverse complements (this assumes that d = k - 1 <= 32 in the bidirectional model).
    template <typename PrefixF, typename SuffixF>
    void ForEachNarrowEntry(size_t begin, size_t end, int d, bool canonical, PrefixF &&on_prefix, SuffixF &&on_suffix) const {
        const int prefix_length = std::min(m_, 32);
        const unsigned prefix_shift = prefix_length ? 64 - 2 * prefix_length : 0;
        const uint64_t suffix_mask = d < 32 ? (1ULL << (2 * d)) - 1 : ~0ULL;
        const bool all = !canonical;
        for (size_t i = begin; i < end; ++i) {
            const IdT left = i, right = i + n_;
            const bool use_left = IsFree(left), use_right = IsFree(right);
            if (!use_left && !use_right) continue;
            uint64_t first = 0, last = 0;
            if (prefix_length) {
                uint64_t offset = sequences_.offset(i);
                first = sequences_.get64(offset, prefix_length);
                last = sequences_.get64(offset + sequences_.length(i) - prefix_length, prefix_length);
            }
            if (!complements_) {
                on_prefix(first << prefix_shift, left, use_left);
                on_suffix(last & suffix_mask, right, use_right);
                continue;
            }
            uint64_t first_rc = prefix_length ? ReverseComplement64(first, prefix_length) : 0;
            uint64_t last_rc = prefix_length ? ReverseComplement64(last, prefix_length) : 0;
            on_prefix(first << prefix_shift, left, use_left & (all | (first <= first_rc)));
            on_suffix(first_rc & suffix_mask, left, use_left & (all | (first_rc <= first)));
            on_prefix(last_rc << prefix_shift, right, use_right & (all | (last_rc <= last)));
            on_suffix(last & suffix_mask, right, use_right & (all | (last <= last_rc)));
        }
    }

    /// Create the sorted lists of the 64-bit prefixes and suffixes of length d of the free ends.
    /// The entries are first distributed by their highest eight bits (each thread going through a part of
    /// the simplitigs), and the entries with the same highest bits are then sorted by the threads.
    void BuildNarrowLists(int d, bool canonical, std::vector<Run<NarrowEntry>> &runs, BlockPool<NarrowEntry> &pool) {
#ifdef KMERCAMEL_GREEDY_STATS
        auto stats_start = KMERCAMEL_STATS_NOW();
#endif
        const int suffix_shift = std::max(0, 2 * d - 8);
        const size_t parts = BuildParts();
        std::vector<std::array<size_t, 256>> prefix_positions(parts), suffix_positions(parts);
        ParallelRanges(n_, parts, [&](size_t begin, size_t end, size_t part) {
            std::array<size_t, 256> prefix_counts{}, suffix_counts{};
            ForEachNarrowEntry(begin, end, d, canonical,
                    [&](uint64_t key, IdT, bool used) { prefix_counts[key >> 56] += used; },
                    [&](uint64_t key, IdT, bool used) { suffix_counts[key >> suffix_shift] += used; });
            prefix_positions[part] = prefix_counts;
            suffix_positions[part] = suffix_counts;
        });
        const std::array<size_t, 257> prefix_starts = PartPositions(prefix_positions);
        const std::array<size_t, 257> suffix_starts = PartPositions(suffix_positions);
        const size_t prefix_total = prefix_starts[256], suffix_total = suffix_starts[256];
        prefixes_.clear();
        prefixes_.resize(prefix_total + PREFIX_PADDING);
        prefix_count_ = prefix_total;
        prefix_tombstones_ = suffix_tombstones_ = 0;
        size_t blocks = (suffix_total + pool.block_entries() - 1) / pool.block_entries();
        if (blocks == 0) blocks = 1;
        NarrowEntry *P = prefixes_.data(), *S = pool.allocate(blocks);
        ParallelRanges(n_, parts, [&](size_t begin, size_t end, size_t part) {
            std::array<size_t, 256> prefix_position = prefix_positions[part], suffix_position = suffix_positions[part];
            // An entry which is not used is written to a place outside of the lists.
            NarrowEntry unused;
            auto place = [&unused](NarrowEntry *list, size_t &position, uint64_t key, IdT end, bool used) {
                const uintptr_t outside = reinterpret_cast<uintptr_t>(&unused), inside = reinterpret_cast<uintptr_t>(list + position);
                NarrowEntry *entry = reinterpret_cast<NarrowEntry *>(outside ^ ((outside ^ inside) & (uintptr_t(0) - uintptr_t(used))));
                entry->key = key;
                entry->id = end;
                position += used;
            };
            ForEachNarrowEntry(begin, end, d, canonical,
                    [&](uint64_t key, IdT end, bool used) { place(P, prefix_position[key >> 56], key, end, used); },
                    [&](uint64_t key, IdT end, bool used) { place(S, suffix_position[key >> suffix_shift], key, end, used); });
        });
#ifdef KMERCAMEL_GREEDY_STATS
        std::cerr << "  build d=" << d << ": " << prefix_total << " prefixes, " << suffix_total << " suffixes, "
                  << KMERCAMEL_STATS_SINCE(stats_start) << " s";
        stats_start = KMERCAMEL_STATS_NOW();
#endif
        const int prefix_low_bit = 64 - 2 * std::min(m_, 32);
        const size_t buffer_bytes = SortBufferBytes();
        std::vector<RawVector<NarrowEntry>> buffers(Threads());
        ParallelFor(512, [&](size_t task, int thread) {
            const size_t i = task / 2;
            if (task % 2 == 0) RadixSort(P + prefix_starts[i], prefix_starts[i + 1] - prefix_starts[i], 56, prefix_low_bit, buffers[thread], buffer_bytes);
            else RadixSort(S + suffix_starts[i], suffix_starts[i + 1] - suffix_starts[i], suffix_shift, 0, buffers[thread], buffer_bytes);
        });
#ifdef KMERCAMEL_GREEDY_STATS
        std::cerr << ", sorting " << KMERCAMEL_STATS_SINCE(stats_start) << " s" << std::endl;
#endif
        runs.clear();
        runs.push_back(MakeRun(S, suffix_total, blocks, pool));
    }

    /// Join the ends with the overlaps from d down to 0, where d <= 32.
    void NarrowPhase(int d) {
        BlockPool<NarrowEntry> pool(std::max<size_t>(GreedyParams().block_entries, 1));
        std::vector<Run<NarrowEntry>> runs;
        BuildNarrowLists(d, false, runs, pool);
        for (; d >= 0; --d) {
            if (prefix_count_ == 0 || TotalCount(runs) == 0) break;
            CleanupIfNeeded(runs, pool);
            LevelPass(d, runs, pool, d > 0);
        }
        prefixes_.clear();
    }

    /// Call on_prefix(key, end) and on_suffix(key, end) for the first 32 nucleotides of the prefixes
    /// and for the suffixes of length d > 32 of the free ends of the simplitigs from begin to end - 1.
    /// If canonical, do so only for the prefixes and suffixes which are not larger than their reverse complements;
    /// this assumes that d = k - 1 in the bidirectional model.
    template <int W, typename PrefixF, typename SuffixF>
    void ForEachWideEntry(size_t begin, size_t end, int d, bool canonical, PrefixF &&on_prefix, SuffixF &&on_suffix) const {
        for (size_t i = begin; i < end; ++i) {
            const IdT left = i, right = i + n_;
            const bool use_left = IsFree(left), use_right = IsFree(right);
            if (!use_left && !use_right) continue;
            const uint64_t offset = sequences_.offset(i), sequence_end = offset + sequences_.length(i);
            if (!complements_) {
                if (use_left) on_prefix(sequences_.get64(offset, 32), left);
                if (use_right) on_suffix(FetchWide<W>(sequences_, sequence_end - d, d), right);
                continue;
            }
            if (use_left) {
                bool as_prefix = true, as_suffix = true;
                WideKey<W> suffix = FetchWideReverseComplement<W>(sequences_, offset, d);
                if (canonical) {
                    WideKey<W> prefix = FetchWide<W>(sequences_, offset, d);
                    as_prefix = prefix <= suffix;
                    as_suffix = suffix <= prefix;
                }
                if (as_prefix) on_prefix(sequences_.get64(offset, 32), left);
                if (as_suffix) on_suffix(suffix, left);
            }
            if (use_right) {
                bool as_prefix = true, as_suffix = true;
                WideKey<W> suffix = FetchWide<W>(sequences_, sequence_end - d, d);
                if (canonical) {
                    WideKey<W> prefix = FetchWideReverseComplement<W>(sequences_, sequence_end - d, d);
                    as_prefix = prefix <= suffix;
                    as_suffix = suffix <= prefix;
                }
                if (as_prefix) on_prefix(ReverseComplement64(sequences_.get64(sequence_end - 32, 32), 32), right);
                if (as_suffix) on_suffix(suffix, right);
            }
        }
    }

    /// Create the sorted lists of the prefixes and of the suffixes of length d > 32 of the free ends.
    template <int W>
    void BuildWideLists(int d, bool canonical, std::vector<Run<Entry<WideKey<W>, IdT>>> &runs,
                        BlockPool<Entry<WideKey<W>, IdT>> &pool) {
        typedef Entry<WideKey<W>, IdT> WideEntry;
#ifdef KMERCAMEL_GREEDY_STATS
        auto stats_start = KMERCAMEL_STATS_NOW();
#endif
        const int suffix_shift = 2 * d - 8;
        const size_t parts = BuildParts();
        std::vector<std::array<size_t, 256>> prefix_positions(parts), suffix_positions(parts);
        ParallelRanges(n_, parts, [&](size_t begin, size_t end, size_t part) {
            std::array<size_t, 256> prefix_counts{}, suffix_counts{};
            ForEachWideEntry<W>(begin, end, d, canonical,
                    [&](uint64_t key, IdT) { ++prefix_counts[key >> 56]; },
                    [&](const WideKey<W> &key, IdT) { ++suffix_counts[Extract64(key, suffix_shift) & 0xFF]; });
            prefix_positions[part] = prefix_counts;
            suffix_positions[part] = suffix_counts;
        });
        const std::array<size_t, 257> prefix_starts = PartPositions(prefix_positions);
        const std::array<size_t, 257> suffix_starts = PartPositions(suffix_positions);
        const size_t prefix_total = prefix_starts[256], suffix_total = suffix_starts[256];
        prefixes_.clear();
        prefixes_.resize(prefix_total + PREFIX_PADDING);
        prefix_count_ = prefix_total;
        prefix_tombstones_ = suffix_tombstones_ = 0;
        size_t blocks = (suffix_total + pool.block_entries() - 1) / pool.block_entries();
        if (blocks == 0) blocks = 1;
        NarrowEntry *P = prefixes_.data();
        WideEntry *S = pool.allocate(blocks);
        ParallelRanges(n_, parts, [&](size_t begin, size_t end, size_t part) {
            std::array<size_t, 256> prefix_position = prefix_positions[part], suffix_position = suffix_positions[part];
            ForEachWideEntry<W>(begin, end, d, canonical,
                    [&](uint64_t key, IdT id) {
                        NarrowEntry &entry = P[prefix_position[key >> 56]++];
                        entry.key = key;
                        entry.id = id;
                    },
                    [&](const WideKey<W> &key, IdT id) {
                        WideEntry &entry = S[suffix_position[Extract64(key, suffix_shift) & 0xFF]++];
                        entry.key = key;
                        entry.id = id;
                    });
        });
#ifdef KMERCAMEL_GREEDY_STATS
        std::cerr << "  build d=" << d << " (wide): " << prefix_total << " prefixes, " << suffix_total << " suffixes, "
                  << KMERCAMEL_STATS_SINCE(stats_start) << " s";
        stats_start = KMERCAMEL_STATS_NOW();
#endif
        {
            const size_t buffer_bytes = SortBufferBytes();
            std::vector<RawVector<NarrowEntry>> prefix_buffers(Threads());
            std::vector<RawVector<WideEntry>> suffix_buffers(Threads());
            ParallelFor(512, [&](size_t task, int thread) {
                const size_t i = task / 2;
                if (task % 2 == 0) RadixSort(P + prefix_starts[i], prefix_starts[i + 1] - prefix_starts[i], 56, 0, prefix_buffers[thread], buffer_bytes);
                else RadixSort(S + suffix_starts[i], suffix_starts[i + 1] - suffix_starts[i], suffix_shift, 0, suffix_buffers[thread], buffer_bytes);
            });
        }
#ifdef KMERCAMEL_GREEDY_STATS
        std::cerr << ", sorting " << KMERCAMEL_STATS_SINCE(stats_start) << " s";
        stats_start = KMERCAMEL_STATS_NOW();
#endif
        // Sort the prefixes with the same first 32 nucleotides by the rest; the list is split among the threads
        // at places where the first 32 nucleotides change.
        // (The simplitigs of the following prefixes are prefetched; first their positions and then their nucleotides.)
        const size_t tie_parts = RangeParts(prefix_total, Threads(), GreedyParams().part_min_entries);
        std::vector<size_t> tie_begins(tie_parts + 1, prefix_total);
        for (size_t part = 0; part < tie_parts; ++part) {
            size_t begin = prefix_total / tie_parts * part + std::min(part, prefix_total % tie_parts);
            if (part > 0) {
                begin = std::max(begin, tie_begins[part - 1]);
                while (begin < prefix_total && begin > 0 && P[begin].key == P[begin - 1].key) ++begin;
            }
            tie_begins[part] = begin;
        }
        ParallelFor(tie_parts, [&](size_t part, int) {
            constexpr size_t AHEAD = 16;
            const size_t part_end = tie_begins[part + 1];
            size_t prefetched = tie_begins[part];
            std::vector<std::pair<WideKey<W>, NarrowEntry>> ties;
            for (size_t begin = tie_begins[part]; begin < part_end;) {
                size_t end = begin + 1;
                while (end < part_end && P[end].key == P[begin].key) ++end;
                for (; prefetched < std::min(end + 2 * AHEAD, part_end); ++prefetched) {
                    sequences_.prefetch_position(SimplitigOf(P[prefetched].id));
                    if (prefetched >= tie_begins[part] + AHEAD) sequences_.prefetch(SimplitigOf(P[prefetched - AHEAD].id));
                }
                if (end - begin > 1) {
                    ties.clear();
                    for (size_t i = begin; i < end; ++i) ties.emplace_back(WidePrefix<W>(P[i].id, m_), P[i]);
                    std::sort(ties.begin(), ties.end(),
                              [](const std::pair<WideKey<W>, NarrowEntry> &a, const std::pair<WideKey<W>, NarrowEntry> &b) {
                                  return a.first < b.first;
                              });
                    for (size_t i = begin; i < end; ++i) P[i] = ties[i - begin].second;
                }
                begin = end;
            }
        });
#ifdef KMERCAMEL_GREEDY_STATS
        std::cerr << ", sorting prefixes by the rest " << KMERCAMEL_STATS_SINCE(stats_start) << " s" << std::endl;
#endif
        runs.clear();
        runs.push_back(MakeRun(S, suffix_total, blocks, pool));
    }

    /// Join the ends with the overlaps from k - 1 down to 33.
    template <int W>
    void WidePhase() {
        typedef Entry<WideKey<W>, IdT> WideEntry;
        // Blocks of a similar size in bytes as for the 64-bit suffixes.
        const size_t block_entries = std::max<size_t>(1, GreedyParams().block_entries * sizeof(NarrowEntry) / sizeof(WideEntry));
        int d = m_;
        if (complements_) {
            BlockPool<WideEntry> pool(block_entries);
            std::vector<Run<WideEntry>> runs;
            BuildWideLists<W>(d, true, runs, pool);
            LevelPass(d, runs, pool, false);
            --d;
        }
        if (d > 32) {
            BlockPool<WideEntry> pool(block_entries);
            std::vector<Run<WideEntry>> runs;
            BuildWideLists<W>(d, false, runs, pool);
            for (; d > 32; --d) {
                if (prefix_count_ == 0 || TotalCount(runs) == 0) break;
                CleanupIfNeeded(runs, pool);
                LevelPass(d, runs, pool, d > 33);
            }
        }
        prefixes_.clear();
    }
public:
    GreedyJoiner(const PackedSequences &sequences, int k, bool complements, bool lower_bound)
            : sequences_(sequences), n_(sequences.size()), m_(k - 1), complements_(complements),
              lower_bound_(lower_bound), free_left_(sequences.size()), free_right_(sequences.size()), reported_d_(k) {
        links_.resize(2 * n_);
        overlaps_.resize(2 * n_);
        ParallelRanges(n_, BuildParts(), [&](size_t begin, size_t end, size_t) {
            for (size_t i = begin; i < end; ++i) {
                links_[i] = FREE_BIT | IdT(i + n_);
                links_[i + n_] = FREE_BIT | IdT(i);
            }
            if (begin < end) {
                std::memset(overlaps_.data() + begin, SimplitigJoins::FREE, end - begin);
                std::memset(overlaps_.data() + n_ + begin, SimplitigJoins::FREE, end - begin);
            }
        });
    }

    SimplitigJoins Compute() {
        if (m_ > 32) {
            switch ((m_ + 31) / 32) {
                case 2: WidePhase<2>(); break;
                case 3: WidePhase<3>(); break;
                default: WidePhase<4>(); break;
            }
            NarrowPhase(32);
        } else if (complements_) {
            {
                // For the largest overlap, each pair of ends is found exactly once using the canonical k-1-mers.
                BlockPool<NarrowEntry> pool(std::max<size_t>(GreedyParams().block_entries, 1));
                std::vector<Run<NarrowEntry>> runs;
                BuildNarrowLists(m_, true, runs, pool);
                LevelPass(m_, runs, pool, false);
                prefixes_.clear();
            }
            if (m_ > 0) NarrowPhase(m_ - 1);
        } else {
            NarrowPhase(m_);
        }
        // The passes for the lowest overlap lengths are skipped when there is nothing left to join.
        ReportProgress(0);
        return SimplitigJoins(n_, std::move(links_), std::move(overlaps_));
    }
};

} // namespace greedy_detail


/// Greedily find the approximate Hamiltonian path with longest overlaps in the overlap graph of the given simplitigs.
/// Each simplitig must have at least k nucleotides.
/// If complements are provided, treat a simplitig and its reverse complement as identical. If so, the resulting
/// Hamiltonian path consists of two paths which are reverse complements of one another.
/// If lower_bound is set to true, return a shortest cycle cover instead.
/// The ends of simplitigs are identified by 32-bit integers unless there are too many of them or force_wide_ids is set.
inline SimplitigJoins OverlapHamiltonianPath(const PackedSequences &simplitigs, int k, bool complements,
                                             bool lower_bound = false, bool force_wide_ids = false) {
    if (k < 1 || k > 127) throw std::invalid_argument("k must be between 1 and 127");
    for (size_t i = 0; i < simplitigs.size(); ++i) {
        if (simplitigs.length(i) < (size_t)k) throw std::invalid_argument("simplitigs must have at least k nucleotides");
    }
    // (With 32-bit numbers of the ends, the largest one is not used; see GreedyJoiner::LOCKED.)
    if (!force_wide_ids && simplitigs.size() < (size_t(1) << 30)) {
        return greedy_detail::GreedyJoiner<uint32_t>(simplitigs, k, complements, lower_bound).Compute();
    }
    return greedy_detail::GreedyJoiner<uint64_t>(simplitigs, k, complements, lower_bound).Compute();
}

/// The simplitigs in their order on the path given by the joins.
/// If reverse complements are considered and there are thus two paths which are reverse complements of one another,
/// this is the path starting in the end with the lowest index.
class SimplitigPath {
    const SimplitigJoins &joins_;
    SimplitigJoins::Order order_;
public:
    SimplitigPath(const SimplitigJoins &joins, bool complements) : joins_(joins) {
        // Find the vertex in the overlap graph with in-degree 0.
        const size_t vertices = joins.size() * (1 + complements);
        size_t start = 0;
        while (start < vertices && !joins.is_free(start)) ++start;
        if (start == vertices) throw std::invalid_argument("the joins do not form a path");
        order_ = joins.PathOrder(start);
    }

    /// The number of simplitigs.
    size_t size() const { return joins_.size(); }

    /// Call visit(index of the simplitig, whether it is reverse complemented, its overlap with the previous simplitig,
    /// its overlap with the next simplitig) for the simplitigs at the positions from begin to end - 1 of the path.
    /// The overlap is -1 for the first and the last simplitig of the path, respectively.
    /// If the simplitigs are given, they are brought to the cache before they are visited.
    template <typename VisitF>
    void ForEach(size_t begin, size_t end, VisitF &&visit, const PackedSequences *simplitigs = nullptr) const {
        const size_t n = joins_.size();
        // How many simplitigs ahead to get the overlap and the position of a simplitig, and the simplitig itself.
        constexpr size_t AHEAD_FAR = KMERCAMEL_AHEAD_FAR, AHEAD_NEAR = KMERCAMEL_AHEAD_NEAR;
        // The overlap with the previous simplitig is stored at the end through which the simplitig is entered.
        int previous_overlap = begin > 0 && begin < end ? joins_.overlap(order_[begin]) : -1;
        for (size_t i = begin; i < end; ++i) {
            if (i + AHEAD_FAR < n) {
                size_t ahead = order_[i + AHEAD_FAR];
                joins_.prefetch_overlap(ahead);
                if (simplitigs != nullptr) simplitigs->prefetch_position(ahead < n ? ahead : ahead - n);
            }
            if (simplitigs != nullptr && i + AHEAD_NEAR < n) {
                size_t ahead = order_[i + AHEAD_NEAR];
                simplitigs->prefetch(ahead < n ? ahead : ahead - n);
            }
            const size_t vertex = order_[i];
            const int next_overlap = i + 1 < n ? joins_.overlap(order_[i + 1]) : -1;
            visit(vertex < n ? vertex : vertex - n, vertex >= n, previous_overlap, next_overlap);
            previous_overlap = next_overlap;
        }
    }

    /// Call visit(index of the simplitig, whether it is reverse complemented) for the simplitig at the given position.
    template <typename VisitF>
    void At(size_t position, VisitF &&visit) const {
        const size_t n = joins_.size(), vertex = order_[position];
        visit(vertex < n ? vertex : vertex - n, vertex >= n);
    }
};

/// Call visit(index of the simplitig, whether it is reverse complemented, its overlap with the previous simplitig,
/// its overlap with the next simplitig) for the simplitigs in the order of the path given by the joins.
/// The overlap is -1 for the first and the last simplitig, respectively.
/// If reverse complements are considered and there are thus two paths which are reverse complements of one another,
/// visit only the one starting in the end with the lowest index.
/// If the simplitigs are given, they are brought to the cache before they are visited.
template <typename VisitF>
void ForEachSimplitigOnPath(const SimplitigJoins &joins, bool complements, VisitF &&visit, const PackedSequences *simplitigs = nullptr) {
    SimplitigPath path(joins, complements);
    path.ForEach(0, path.size(), visit, simplitigs);
}

namespace greedy_detail {
    using ::OutputBuffer;

    inline void ToLowerCase(char *chars, size_t length) {
        for (size_t i = 0; i < length; ++i) chars[i] |= 0x20;
    }

    /// The number of characters which may be written by DecodeSimplitig behind the decoded ones.
    constexpr size_t DECODE_OVERRUN = 31;

    /// Write the nucleotides [from, to) of the simplitig at the given place (or of its reverse complement) as characters.
    /// Up to DECODE_OVERRUN more characters may be written behind them.
    template <typename SequencesT>
    inline void DecodeSimplitig(const SequencesT &simplitigs, const SequencePlace &simplitig, bool reversed, size_t from, size_t to, char *out) {
        if (!reversed) simplitigs.decode_overrunning(simplitig.offset + from, to - from, out);
        else simplitigs.decode_reverse_complement_overrunning(simplitig.offset + simplitig.length - to, to - from, out);
    }

    /// The length of a masked superstring, or of its part, and the statistics of its mask minimizing the number of ones.
    struct SuperstringStatistics {
        size_t length = 0;
        MaskStatistics mask;
    };

    /// Write the part of the masked superstring (with the mask minimizing the number of ones) for the simplitig
    /// at the given place given its overlap with the next simplitig (or -1).
    template <typename SequencesT>
    inline void WriteMaskedSimplitig(const SequencesT &simplitigs, const SequencePlace &simplitig, bool reversed, int next_overlap,
                                     int k, OutputBuffer &out, SuperstringStatistics &statistics) {
        // All nucleotides are printed except for those overlapping with the next simplitig.
        const size_t printed = simplitig.length - std::max(next_overlap, 0);
        const size_t masked = simplitig.length - k + 1;
        char *place = out.reserve(printed, DECODE_OVERRUN);
        DecodeSimplitig(simplitigs, simplitig, reversed, 0, printed, place);
        ToLowerCase(place + masked, printed - masked);
        statistics.mask.Add(true, masked);
        statistics.mask.Add(false, printed - masked);
        statistics.length += printed;
    }

    /// The number of simplitigs whose output is formatted at once by a thread, and whether it is worth using more threads.
    inline size_t PathBatchSize(const PackedSequences &simplitigs) {
        constexpr size_t TARGET_CHARACTERS = size_t(1) << 19;
        const size_t average = simplitigs.total_length() / std::max<size_t>(simplitigs.size(), 1) + 1;
        return std::min<size_t>(std::max<size_t>(TARGET_CHARACTERS / average, 1), size_t(1) << 16);
    }
    inline bool WritePathInBatches(const PackedSequences &simplitigs) {
        return Threads() > 1 && simplitigs.size() >= KMERCAMEL_PATH_ORDER_MIN_SIZE;
    }

    using ::WriteInBatches;
}

/// Construct the superstring and its mask from the given joins of simplitigs forming a path in the overlap graph.
/// If reverse complements are considered and the path thus consists of two paths which are reverse complements of
/// one another, return only one of them.
/// If maskf is given, output there also the superstring with the mask maximizing the number of ones.
/// With more threads, the output for consecutive parts of the path is prepared by the threads and written in order.
template <typename kmer_t, typename kh_wrapper_t >
size_t SuperstringFromPath(kh_wrapper_t, kmer_t, const SimplitigJoins &joins, const PackedSequences &simplitigs,
                           std::ostream& of, std::ostream *maskf, const int k, const bool complements) {
    using greedy_detail::OutputBuffer;
    /// The results for a part of the path.
    struct Part {
        greedy_detail::SuperstringStatistics min_one;
        MaskStatistics max_stats;
    };
    Part total;
    auto add_part = [&total](Part &part) {
        total.min_one.length += part.min_one.length;
        total.min_one.mask.Append(part.min_one.mask);
        total.max_stats.Append(part.max_stats);
    };
    const SimplitigPath path(joins, complements);
    const size_t n = path.size();
    const bool batches = greedy_detail::WritePathInBatches(simplitigs);
    if (maskf == nullptr) {
        // Write the simplitigs at the given positions of the path.
        auto format = [&](size_t begin, size_t end, OutputBuffer &out, Part &part) {
            path.ForEach(begin, end, [&](size_t index, bool reversed, int, int next_overlap) {
                greedy_detail::WriteMaskedSimplitig(simplitigs, simplitigs.place(index), reversed, next_overlap, k, out, part.min_one);
            }, &simplitigs);
        };
        if (batches) {
            greedy_detail::WriteInBatches<Part>(n, greedy_detail::PathBatchSize(simplitigs), {&of},
                    [&](size_t begin, size_t end, std::vector<OutputBuffer> &buffers, Part &part) { format(begin, end, buffers[0], part); },
                    [&](Part &part, std::vector<OutputBuffer> &) { add_part(part); });
        } else {
            OutputBuffer out(of);
            format(0, n, out, total);
        }
        WriteSuperstringLog(total.min_one.length, "min-one", total.min_one.mask);
        return total.min_one.length;
    }

    // Output also the mask maximizing the number of ones, for which the set of the represented k-mers is needed.
    const KMerSet<kmer_t> kmers = KMerSetFromSequences<kmer_t>(simplitigs, k, complements);
    auto is_represented = [&](const kmer_t &kmer) {
        if (!complements) return kmers.Contains(kmer);
        const kmer_t reverse_complement = ReverseComplement(kmer, k);
        return kmers.Contains(reverse_complement < kmer ? reverse_complement : kmer);
    };
    const kmer_t kmer_mask = (kmer_t(1) << (2 * k)) - kmer_t(1);
    auto format = [&](size_t begin, size_t end, OutputBuffer &out, OutputBuffer &mask_out, Part &part) {
        std::string current;
        // The last k-mer of the previous simplitig.
        kmer_t last = 0;
        if (begin > 0 && begin < end) {
            path.At(begin - 1, [&](size_t index, bool reversed) {
                size_t simplitig_length = simplitigs.length(index);
                current.resize(k + greedy_detail::DECODE_OVERRUN);
                greedy_detail::DecodeSimplitig(simplitigs, simplitigs.place(index), reversed, simplitig_length - k, simplitig_length, &current[0]);
                for (int i = 0; i < k; ++i) last = (last << 2) | kmer_t(nucleotideToInt[(uint8_t)current[i]]);
            });
        }
        path.ForEach(begin, end, [&](size_t index, bool reversed, int previous_overlap, int next_overlap) {
            size_t simplitig_length = simplitigs.length(index);
            current.resize(simplitig_length + greedy_detail::DECODE_OVERRUN);
            greedy_detail::DecodeSimplitig(simplitigs, simplitigs.place(index), reversed, 0, simplitig_length, &current[0]);
            if (previous_overlap >= 0) {
                // The mask of the k-mers starting in the previous simplitig and ending in this one.
                for (int j = 0; j < k - previous_overlap - 1; ++j) {
                    last = ((last << 2) | kmer_t(nucleotideToInt[(uint8_t)current[previous_overlap + j]])) & kmer_mask;
                    bool present = is_represented(last);
                    mask_out.put(Masked(NucleotideAtIndex(last, k, 0), present));
                    part.max_stats.Add(present);
                }
            }
            size_t printed = simplitig_length - std::max(next_overlap, 0);
            size_t masked = simplitig_length - k + 1;
            part.min_one.mask.Add(true, masked);
            part.min_one.mask.Add(false, printed - masked);
            part.max_stats.Add(true, masked);
            std::memcpy(mask_out.reserve(masked), current.data(), masked);
            last = 0;
            for (size_t i = masked - 1; i < simplitig_length; ++i) {
                last = (last << 2) | kmer_t(nucleotideToInt[(uint8_t)current[i]]);
            }
            greedy_detail::ToLowerCase(&current[masked], simplitig_length - masked);
            std::memcpy(out.reserve(printed), current.data(), printed);
            // The trailing k-1 characters.
            if (next_overlap < 0) std::memcpy(mask_out.reserve(k - 1), current.data() + masked, k - 1);
            part.min_one.length += printed;
        }, &simplitigs);
    };
    if (batches) {
        greedy_detail::WriteInBatches<Part>(n, greedy_detail::PathBatchSize(simplitigs), {&of, maskf},
                [&](size_t begin, size_t end, std::vector<OutputBuffer> &buffers, Part &part) { format(begin, end, buffers[0], buffers[1], part); },
                [&](Part &part, std::vector<OutputBuffer> &) { add_part(part); });
    } else {
        OutputBuffer out(of), mask_out(*maskf);
        format(0, n, out, mask_out, total);
    }
    (*maskf) << std::endl;
    WriteSuperstringLog(total.min_one.length, "min-one", total.min_one.mask);
    WriteSuperstringLog(total.min_one.length, "max-one", total.max_stats);
    return total.min_one.length;
}

/// Get the approximated shortest superstring of the k-mers of the given simplitigs using the global greedy algorithm.
///
/// If complements are provided, treat k-mer and its complement as identical.
/// If this is the case, the simplitigs are expected not to contain both k-mer and its complement.
template <typename kmer_t, typename kh_wrapper_t>
void Global(kh_wrapper_t wrapper, kmer_t kmerType, const PackedSequences &simplitigs, std::ostream& of, std::ostream *maskf, int k, bool complements) {
    if (simplitigs.empty()) {
        throw std::invalid_argument("input cannot be empty");
    }
    auto joins = OverlapHamiltonianPath(simplitigs, k, complements);
    WriteLog("Finished 2. part: Hamiltonian path.");
    SuperstringFromPath(wrapper, kmerType, joins, simplitigs, of, maskf, k, complements);
}
