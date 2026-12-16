#pragma once

// A set of k-mers stored in sorted arrays, which is built by several threads without a hash table.
//
// The k-mers are stored after applying a fixed bijection which makes them look like random numbers ("mixing"),
// so that they are spread uniformly whatever the input is. They are split into partitions by their highest bits.
// While the input is read, the threads add the k-mers to the partitions, each of which consists of a sorted array
// of distinct k-mers and of the k-mers which were added recently; when there are too many of the latter, they are
// sorted and merged into the former (so the memory is proportional to the number of distinct k-mers even if they
// occur many times). In the resulting set, a k-mer is found using an index by its next bits, which leaves only
// a few k-mers to examine.
//
// Each k-mer comes with eight bits telling which nucleotides were seen next to it in the input (its extensions);
// simplitigs are computed by following them (see global_sparse.h), which needs just one lookup per k-mer.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

#include "kmers.h"
#include "sequences.h"
#include "threads.h"
#include "fasta_reader.h"

#ifdef __GLIBC__
#include <malloc.h>
#endif

namespace kmer_set_detail {
    /// Return the memory which the program has released to the system. (Released memory obtained by malloc is
    /// otherwise kept for later allocations of similar sizes, which may never come.)
    inline void ReturnReleasedMemory() {
#ifdef __GLIBC__
        malloc_trim(0);
#endif
    }

    /// A 64-bit part of a k-mer; the k-mers of any type may be accessed through it.
    typedef uint64_t __attribute__((may_alias)) Limb;

    /// The highest bit of the type of the k-mers. It is not used by any k-mer (as 2k is at most the number of bits
    /// minus two) and serves as a flag of the k-mers stored in a set (see KMerSet::Claim).
    constexpr uint64_t FLAG = uint64_t(1) << 63;

    template <typename kmer_t>
    constexpr int Limbs() { return int(sizeof(kmer_t) / sizeof(uint64_t)); }

    /// The part of the k-mer with its highest bits.
    template <typename kmer_t>
    inline Limb *TopLimb(kmer_t *kmer) {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
        return reinterpret_cast<Limb *>(kmer);
#else
        return reinterpret_cast<Limb *>(kmer) + Limbs<kmer_t>() - 1;
#endif
    }

    /// The value stored at the given place without its flag, which may be changed by other threads at the same time.
    template <typename kmer_t>
    KMERCAMEL_ALWAYS_INLINE kmer_t Load(const kmer_t *place) {
        kmer_t kmer;
        const Limb *source = reinterpret_cast<const Limb *>(place);
        const Limb *top = TopLimb(const_cast<kmer_t *>(place));
        Limb *target = reinterpret_cast<Limb *>(&kmer);
        for (int i = 0; i < Limbs<kmer_t>(); ++i) {
            target[i] = source + i == top ? __atomic_load_n(top, __ATOMIC_RELAXED) & ~FLAG : source[i];
        }
        return kmer;
    }

    /// The lowest 64 bits of the k-mer.
    template <typename kmer_t>
    KMERCAMEL_ALWAYS_INLINE uint64_t Low64(const kmer_t &kmer) { return static_cast<uint64_t>(kmer); }

    // ----- Mixing: bijections on the integers with two bits less than the type of the k-mers. -----

    constexpr uint64_t MIX_1 = 0xff51afd7ed558ccdULL, MIX_2 = 0xc4ceb9fe1a85ec53ULL;
    constexpr uint64_t MASK_62 = (uint64_t(1) << 62) - 1, MASK_63 = (uint64_t(1) << 63) - 1;

    /// The inverse of an odd number modulo 2^64 (by Newton's iteration).
    constexpr uint64_t Inverse(uint64_t odd) {
        uint64_t inverse = odd;
        for (int i = 0; i < 6; ++i) inverse *= 2 - odd * inverse;
        return inverse;
    }

    /// A bijection on 62-bit integers: each of its steps (a multiplication by an odd number and an exclusive or
    /// with the higher bits shifted down) can be undone.
    KMERCAMEL_ALWAYS_INLINE uint64_t Mix62(uint64_t x) {
        x ^= x >> 31;
        x = (x * MIX_1) & MASK_62;
        x ^= x >> 29;
        x = (x * MIX_2) & MASK_62;
        x ^= x >> 32;
        return x;
    }
    inline uint64_t Unmix62(uint64_t x) {
        x ^= x >> 32;
        x = (x * Inverse(MIX_2)) & MASK_62;
        x ^= (x >> 29) ^ (x >> 58);
        x = (x * Inverse(MIX_1)) & MASK_62;
        x ^= x >> 31;
        return x;
    }

    /// A function of a 64-bit integer and the number of a round whose values look random.
    KMERCAMEL_ALWAYS_INLINE uint64_t Scramble(uint64_t x, int round) {
        x += 0x9e3779b97f4a7c15ULL * uint64_t(round + 1);
        x ^= x >> 33;
        x *= MIX_1;
        x ^= x >> 33;
        x *= MIX_2;
        x ^= x >> 33;
        return x;
    }
    constexpr int ROUNDS = 3;

    template <typename kmer_t>
    struct Mixer;

    template <>
    struct Mixer<uint64_t> {
        static constexpr int BITS = 62;
        static KMERCAMEL_ALWAYS_INLINE uint64_t Mix(uint64_t x) { return Mix62(x); }
        static uint64_t Unmix(uint64_t x) { return Unmix62(x); }
    };

    /// For longer k-mers, the two halves are mixed with each other in several rounds: one half is combined with
    /// a function of the other one and the halves are swapped, which can be undone for any function.
    template <>
    struct Mixer<__uint128_t> {
        static constexpr int BITS = 126;
        static KMERCAMEL_ALWAYS_INLINE __uint128_t Mix(__uint128_t x) {
            uint64_t left = uint64_t(x >> 63), right = uint64_t(x) & MASK_63;
            for (int round = 0; round < ROUNDS; ++round) {
                const uint64_t combined = left ^ (Scramble(right, round) & MASK_63);
                left = right;
                right = combined;
            }
            return (__uint128_t(left) << 63) | right;
        }
        static __uint128_t Unmix(__uint128_t x) {
            uint64_t left = uint64_t(x >> 63), right = uint64_t(x) & MASK_63;
            for (int round = ROUNDS - 1; round >= 0; --round) {
                const uint64_t original = right ^ (Scramble(left, round) & MASK_63);
                right = left;
                left = original;
            }
            return (__uint128_t(left) << 63) | right;
        }
    };

    template <>
    struct Mixer<uint256_t> {
        static constexpr int BITS = 254;
        typedef __uint128_t Half;
        static Half Mask() { return (Half(1) << 127) - 1; }
        static Half ScrambleHalf(Half x, int round) {
            const uint64_t low = Scramble(uint64_t(x) ^ Scramble(uint64_t(x >> 64), round), round + ROUNDS);
            const uint64_t high = Scramble(uint64_t(x >> 64) + low, round + 2 * ROUNDS);
            return ((Half(high) << 64) | low) & Mask();
        }
        static uint256_t Mix(const uint256_t &x) {
            Half left = Half(x >> 127), right = Half(x) & Mask();
            for (int round = 0; round < ROUNDS; ++round) {
                const Half combined = left ^ ScrambleHalf(right, round);
                left = right;
                right = combined;
            }
            return (uint256_t(left) << 127) | uint256_t(right);
        }
        static uint256_t Unmix(const uint256_t &x) {
            Half left = Half(x >> 127), right = Half(x) & Mask();
            for (int round = ROUNDS - 1; round >= 0; --round) {
                const Half original = right ^ ScrambleHalf(left, round);
                right = left;
                left = original;
            }
            return (uint256_t(left) << 127) | uint256_t(right);
        }
    };

    // ----- Records: a mixed k-mer followed by a byte with its extensions, without any padding. -----

    template <typename kmer_t>
    constexpr size_t RecordSize() { return sizeof(kmer_t) + 1; }
    template <typename kmer_t>
    KMERCAMEL_ALWAYS_INLINE kmer_t RecordKey(const char *record) {
        kmer_t key;
        std::memcpy(static_cast<void *>(&key), record, sizeof(kmer_t));
        return key;
    }
    template <typename kmer_t>
    KMERCAMEL_ALWAYS_INLINE void WriteRecord(char *record, const kmer_t &key, uint8_t extensions) {
        std::memcpy(record, static_cast<const void *>(&key), sizeof(kmer_t));
        record[sizeof(kmer_t)] = char(extensions);
    }

    /// Sort the records by their keys, which may differ only in the given number of their lowest bits and are
    /// expected to be spread uniformly: the records are distributed by the highest of these bits to the working
    /// space and then sorted within the groups. Return the sorted records, which are either in their original
    /// place or in the working space.
    template <typename kmer_t>
    char *SortRecords(char *records, size_t count, int bits, RawVector<char> &space) {
        // (It is static so that the lambdas below may use it without capturing it.)
        static constexpr size_t SIZE = RecordSize<kmer_t>();
        // Sort a few records by insertion.
        auto sort_few = [](char *group, size_t group_count) {
            char moved[SIZE];
            for (size_t i = 1; i < group_count; ++i) {
                const kmer_t key = RecordKey<kmer_t>(group + i * SIZE);
                if (!(key < RecordKey<kmer_t>(group + (i - 1) * SIZE))) continue;
                std::memcpy(moved, group + i * SIZE, SIZE);
                size_t j = i;
                for (; j > 0 && key < RecordKey<kmer_t>(group + (j - 1) * SIZE); --j) std::memcpy(group + j * SIZE, group + (j - 1) * SIZE, SIZE);
                std::memcpy(group + j * SIZE, moved, SIZE);
            }
        };
        // Sort records which may contain many equal keys.
        auto sort_many = [](char *group, size_t group_count) {
            std::vector<std::pair<kmer_t, uint8_t>> pairs(group_count);
            for (size_t i = 0; i < group_count; ++i) pairs[i] = {RecordKey<kmer_t>(group + i * SIZE), uint8_t(group[i * SIZE + sizeof(kmer_t)])};
            std::sort(pairs.begin(), pairs.end(), [](const std::pair<kmer_t, uint8_t> &a, const std::pair<kmer_t, uint8_t> &b) { return a.first < b.first; });
            for (size_t i = 0; i < group_count; ++i) WriteRecord(group + i * SIZE, pairs[i].first, pairs[i].second);
        };
        constexpr size_t FEW = 48;
        if (count <= FEW) {
            sort_few(records, count);
            return records;
        }
        // Four to eight records per group; the numbers of the records are kept in 32 bits.
        int digit = 1;
        while (digit < 16 && digit < bits && (size_t(8) << digit) <= count) ++digit;
        if (bits <= 0 || count >= (size_t(1) << 32)) {
            sort_many(records, count);
            return records;
        }
        const int shift = bits - digit;
        const uint64_t mask = (uint64_t(1) << digit) - 1;
        std::vector<uint32_t> starts((size_t(1) << digit) + 1, 0);
        for (size_t i = 0; i < count; ++i) ++starts[(Low64(RecordKey<kmer_t>(records + i * SIZE) >> shift) & mask) + 1];
        for (size_t group = 0; group <= mask; ++group) starts[group + 1] += starts[group];
        if (space.size() < count * SIZE) {
            space.clear();
            space.resize(count * SIZE);
        }
        char *sorted = space.data();
        {
            std::vector<uint32_t> positions(starts.begin(), starts.end() - 1);
            for (size_t i = 0; i < count; ++i) {
                const size_t group = Low64(RecordKey<kmer_t>(records + i * SIZE) >> shift) & mask;
                std::memcpy(sorted + size_t(positions[group]++) * SIZE, records + i * SIZE, SIZE);
            }
        }
        for (size_t group = 0; group <= mask; ++group) {
            const size_t group_count = starts[group + 1] - starts[group];
            if (group_count <= FEW) sort_few(sorted + size_t(starts[group]) * SIZE, group_count);
            else sort_many(sorted + size_t(starts[group]) * SIZE, group_count);
        }
        return sorted;
    }

    /// For four bits, the bits in the opposite order.
    constexpr uint8_t REVERSED_4_BITS[16] = {0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15};

    /// An array of bytes for data which are large in total but consist of many parts. A larger array gets its
    /// memory directly from the system (where supported), so that the memory is returned to the system as soon as
    /// the array is released (which need not be the case for memory obtained by malloc) and the array is enlarged
    /// without being copied.
    class SystemBuffer {
        /// (Smaller arrays are better served by malloc: mapping and unmapping memory is slow, the more so the more
        /// threads are running.)
        static constexpr size_t MAPPED_FROM = size_t(1) << 16;
        char *data_ = nullptr;
        size_t size_ = 0, capacity_ = 0;
        bool mapped_ = false;

        static size_t RoundToPages(size_t bytes) { return (bytes + 4095) & ~size_t(4095); }

        /// An array has grown too large for malloc and its memory obtained by malloc has been released. There are
        /// typically thousands of such arrays which grow at the same pace, so no arrays of that size are going to be
        /// needed any more; the released memory is thus returned to the system after each thousand of such events.
        static void ReleasedForMapping() {
            static std::atomic<size_t> count{0};
            if (count.fetch_add(1, std::memory_order_relaxed) % 1024 == 1023) ReturnReleasedMemory();
        }

        void reallocate(size_t capacity) {
#if defined(__linux__) && defined(MREMAP_MAYMOVE)
            if (capacity >= MAPPED_FROM) {
                capacity = RoundToPages(capacity);
                void *memory;
                if (mapped_) {
                    memory = mremap(data_, capacity_, capacity, MREMAP_MAYMOVE);
                } else {
                    memory = mmap(nullptr, capacity, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
                    if (memory != MAP_FAILED) {
                        if (size_) std::memcpy(memory, data_, size_);
                        if (data_ != nullptr) {
                            std::free(data_);
                            ReleasedForMapping();
                        }
                    }
                }
                if (memory == MAP_FAILED) throw std::bad_alloc();
                data_ = static_cast<char *>(memory);
                capacity_ = capacity;
                mapped_ = true;
                return;
            }
            if (mapped_) {
                // The array has become small (or is being released).
                char *memory = capacity ? static_cast<char *>(std::malloc(capacity)) : nullptr;
                if (capacity && memory == nullptr) throw std::bad_alloc();
                if (capacity) std::memcpy(memory, data_, std::min(size_, capacity));
                munmap(data_, capacity_);
                data_ = memory;
                capacity_ = capacity;
                mapped_ = false;
                return;
            }
#endif
            if (capacity == 0) {
                std::free(data_);
                data_ = nullptr;
            } else {
                char *memory = static_cast<char *>(std::realloc(data_, capacity));
                if (memory == nullptr) throw std::bad_alloc();
                data_ = memory;
            }
            capacity_ = capacity;
        }
    public:
        SystemBuffer() = default;
        SystemBuffer(const SystemBuffer &) = delete;
        SystemBuffer &operator=(const SystemBuffer &) = delete;
        SystemBuffer(SystemBuffer &&other) noexcept : data_(other.data_), size_(other.size_), capacity_(other.capacity_), mapped_(other.mapped_) {
            other.data_ = nullptr;
            other.size_ = other.capacity_ = 0;
            other.mapped_ = false;
        }
        SystemBuffer &operator=(SystemBuffer &&other) noexcept {
            if (this != &other) {
                clear();
                data_ = other.data_;
                size_ = other.size_;
                capacity_ = other.capacity_;
                mapped_ = other.mapped_;
                other.data_ = nullptr;
                other.size_ = other.capacity_ = 0;
                other.mapped_ = false;
            }
            return *this;
        }
        ~SystemBuffer() { clear(); }

        char *data() { return data_; }
        const char *data() const { return data_; }
        size_t size() const { return size_; }
        bool empty() const { return size_ == 0; }
        size_t capacity() const { return capacity_; }
        /// Whether the memory of the array is returned to the system as soon as the array is released.
        bool mapped() const { return mapped_; }
        /// Change the size; the capacity grows geometrically if `spare`, and just as needed otherwise.
        void resize(size_t size, bool spare) {
            if (size > capacity_) reallocate(spare ? std::max(size, capacity_ + capacity_ / 2 + 64) : size);
            size_ = size;
        }
        /// Make sure that the capacity is at least the given one.
        void reserve(size_t capacity) {
            if (capacity > capacity_) reallocate(capacity);
        }
        /// Release the memory behind the used part of the array.
        void shrink_to_fit() {
            if (capacity_ > size_ && !(mapped_ && RoundToPages(size_) == capacity_)) reallocate(size_);
        }
        /// Release the memory.
        void clear() {
            size_ = 0;
            if (capacity_) reallocate(0);
        }
    };
}

/// A set of k-mers (canonical ones in the bidirectional model) for a fixed k, with their extensions:
/// the bit c of the extensions of a k-mer tells that the k-mer was followed by the nucleotide c somewhere in the input
/// and the bit 4 + c that it was preceded by the nucleotide c (for a k-mer stored as its reverse complement, this is
/// meant for the reverse complement). An extension need not lead to a k-mer of the set (e.g., after filtering).
template <typename kmer_t>
class KMerSet {
    typedef kmer_set_detail::Mixer<kmer_t> Mixer;
public:
    /// The number of the highest bits of the mixed k-mers which give their partitions.
    static constexpr int PARTITION_BITS = 12;
    static constexpr size_t PARTITIONS = size_t(1) << PARTITION_BITS;
    /// The number of k-mers which are examined at once when looking for a k-mer.
    static constexpr size_t SCAN = 8;

    /// The mixed form of a k-mer, in which it is stored and looked up.
    static KMERCAMEL_ALWAYS_INLINE kmer_t Mix(const kmer_t &kmer) { return Mixer::Mix(kmer); }
    /// The partition of a mixed k-mer.
    static KMERCAMEL_ALWAYS_INLINE size_t PartitionOf(const kmer_t &mixed) {
        return size_t(kmer_set_detail::Low64(mixed >> (Mixer::BITS - PARTITION_BITS)));
    }

    /// The k-mers among which a given k-mer may be: those of a partition with the same value of some of their bits.
    struct Lookup {
        /// The k-mers of the partition and the place in its index with the positions of the first k-mer of the part
        /// and of the first k-mer behind it.
        kmer_t *kmers;
        const uint32_t *index;
        /// The part itself.
        kmer_t *first, *last;
    };

    /// What is needed for looking up k-mers; meant to be copied to local variables of the functions which do so.
    class Finder {
        friend class KMerSet;
        kmer_t *kmers_;
        uint8_t *extensions_;
        const uint32_t *index_;
        /// The positions of the first k-mers of the partitions.
        const uint64_t *begins_;
        /// The number of the places of the index for a partition, and the bits of the mixed k-mers selecting among them.
        size_t index_stride_;
        uint64_t bucket_mask_;
        int bucket_shift_;
    public:
        /// Start looking for the given mixed k-mer: find the place in the index for it, without accessing it.
        KMERCAMEL_ALWAYS_INLINE void Prepare(const kmer_t &mixed, Lookup &lookup) const {
            const size_t partition = PartitionOf(mixed);
            lookup.kmers = kmers_ + begins_[partition];
            lookup.index = index_ + partition * index_stride_ + (kmer_set_detail::Low64(mixed >> bucket_shift_) & bucket_mask_);
            KMERCAMEL_PREFETCH(lookup.index);
        }
        /// Continue looking for a k-mer (after the index has been brought to the cache): find where it may be.
        KMERCAMEL_ALWAYS_INLINE void LoadRange(Lookup &lookup) const {
            lookup.first = lookup.kmers + lookup.index[0];
            lookup.last = lookup.kmers + lookup.index[1];
            KMERCAMEL_PREFETCH_WRITE(lookup.first);
            KMERCAMEL_PREFETCH_WRITE(reinterpret_cast<const char *>(lookup.last) - 1);
        }
        /// Finish looking for a k-mer (after the k-mers among which it may be have been brought to the cache):
        /// return the place where the given mixed k-mer is stored, or nullptr.
        /// There are no branches depending on the k-mers, which could not be predicted: SCAN places are compared at once
        /// (if there are fewer of them, the first one is compared repeatedly).
        KMERCAMEL_ALWAYS_INLINE kmer_t *Find(const Lookup &lookup, const kmer_t &mixed) const {
            kmer_t *first = lookup.first, *found = nullptr;
            size_t length = lookup.last - lookup.first;
            for (;;) {
                for (size_t i = 0; i < SCAN; ++i) {
                    kmer_t *place = first + (i < length ? i : 0);
                    found = kmer_set_detail::Load(place) == mixed ? place : found;
                }
                if (length <= SCAN) return found;
                first += SCAN;
                length -= SCAN;
            }
        }
        /// The place of the extensions of the k-mer stored at the given place.
        KMERCAMEL_ALWAYS_INLINE uint8_t *Extensions(const kmer_t *place) const { return extensions_ + (place - kmers_); }
    };
private:
    int k_ = 0;
    /// The mixed k-mers in the increasing order (the partitions one after another), followed by one unused place.
    /// (A single array, as the system can provide large arrays with huge pages, without which looking up k-mers
    /// at random places is much slower.)
    RawVector<kmer_t> kmers_;
    /// The extensions of the k-mers.
    RawVector<uint8_t> extensions_;
    /// For each partition and each value of some of the bits of the mixed k-mers following the bits of the partition,
    /// the number of the k-mers of the partition with a lower value of these bits (and the number of all of them).
    RawVector<uint32_t> index_;
    /// The positions of the first k-mers of the partitions, followed by the number of all k-mers.
    std::vector<uint64_t> begins_;
    int index_bits_ = 0;
public:
    KMerSet() : begins_(PARTITIONS + 1, 0) {}
    KMerSet(const KMerSet &) = delete;
    KMerSet &operator=(const KMerSet &) = delete;
    KMerSet(KMerSet &&) = default;
    KMerSet &operator=(KMerSet &&) = default;

    /// Create the set from its partitions: sizes[p] is the number of the k-mers of the partition p, and
    /// fill(p, kmers, extensions) writes its mixed k-mers in the increasing order and their extensions to the given
    /// places. It is called by several threads at once (for different partitions) and it is expected to release
    /// what the partition was kept in, so that the k-mers are not in the memory twice. It returns whether some of
    /// the released memory was obtained by malloc, which keeps such memory for further use; it is then returned to
    /// the system a few times while the set is being filled (between the rounds, when no other thread is running).
    template <typename FillF>
    KMerSet(int k, const std::vector<size_t> &sizes, FillF &&fill) : k_(k), begins_(PARTITIONS + 1, 0) {
        for (size_t p = 0; p < PARTITIONS; ++p) begins_[p + 1] = begins_[p] + sizes[p];
        const size_t total = begins_[PARTITIONS];
        // Three to six k-mers on average for each place of the index (the mixed k-mers are spread uniformly).
        const int low_bits = Mixer::BITS - PARTITION_BITS;
        while (index_bits_ < 28 && index_bits_ < low_bits && ((size_t(6) * PARTITIONS) << index_bits_) < total) ++index_bits_;
        const size_t stride = (size_t(1) << index_bits_) + 1;
        kmers_.resize(total + 1);
        extensions_.resize(total + 1);
        index_.resize(PARTITIONS * stride);
        std::memset(static_cast<void *>(&kmers_[total]), 0xFF, sizeof(kmer_t));
        extensions_[total] = 0;
        const int bucket_shift = low_bits - index_bits_;
        const uint64_t bucket_mask = (uint64_t(1) << index_bits_) - 1;
        // (Also the memory released while the k-mers were being collected is returned to the system.)
        kmer_set_detail::ReturnReleasedMemory();
        constexpr size_t ROUND = PARTITIONS / 8;
        for (size_t round = 0; round < PARTITIONS; round += ROUND) {
            std::atomic<bool> released{false};
            ParallelFor(ROUND, [&](size_t i, int) {
                const size_t p = round + i;
                const size_t count = begins_[p + 1] - begins_[p];
                kmer_t *kmers = kmers_.data() + begins_[p];
                if (fill(p, kmers, extensions_.data() + begins_[p])) released.store(true, std::memory_order_relaxed);
                uint32_t *index = index_.data() + p * stride;
                size_t position = 0;
                for (size_t bucket = 0; bucket <= bucket_mask; ++bucket) {
                    index[bucket] = uint32_t(position);
                    while (position < count && (kmer_set_detail::Low64(kmers[position] >> bucket_shift) & bucket_mask) == bucket) ++position;
                }
                index[bucket_mask + 1] = uint32_t(count);
            });
            if (released) kmer_set_detail::ReturnReleasedMemory();
        }
    }

    int k() const { return k_; }
    size_t size() const { return begins_[PARTITIONS]; }
    bool empty() const { return size() == 0; }
    /// The places of the k-mers of the given partition.
    kmer_t *partition_begin(size_t partition) { return kmers_.data() + begins_[partition]; }
    kmer_t *partition_end(size_t partition) { return kmers_.data() + begins_[partition + 1]; }

    Finder finder() const {
        Finder result;
        result.kmers_ = const_cast<kmer_t *>(kmers_.data());
        result.extensions_ = const_cast<uint8_t *>(extensions_.data());
        result.index_ = index_.data();
        result.begins_ = begins_.data();
        result.index_stride_ = (size_t(1) << index_bits_) + 1;
        result.bucket_mask_ = (uint64_t(1) << index_bits_) - 1;
        result.bucket_shift_ = Mixer::BITS - PARTITION_BITS - index_bits_;
        return result;
    }

    /// Return the place where the k-mer is stored, or nullptr if it is not in the set.
    const kmer_t *Find(const kmer_t &kmer) const {
        const Finder find = finder();
        const kmer_t mixed = Mix(kmer);
        Lookup lookup;
        find.Prepare(mixed, lookup);
        find.LoadRange(lookup);
        return find.Find(lookup, mixed);
    }
    bool Contains(const kmer_t &kmer) const { return Find(kmer) != nullptr; }

    /// The k-mer stored at the given place.
    static KMERCAMEL_ALWAYS_INLINE kmer_t At(const kmer_t *place) { return Mixer::Unmix(kmer_set_detail::Load(place)); }
    /// Claim the k-mer stored at the given place: return true to exactly one of the callers for each k-mer
    /// (which may be different threads calling at the same time if concurrent).
    static KMERCAMEL_ALWAYS_INLINE bool Claim(kmer_t *place, bool concurrent) {
        kmer_set_detail::Limb *top = kmer_set_detail::TopLimb(place);
        if (!concurrent) {
            if (*top & kmer_set_detail::FLAG) return false;
            *top |= kmer_set_detail::FLAG;
            return true;
        }
        if (__atomic_load_n(top, __ATOMIC_RELAXED) & kmer_set_detail::FLAG) return false;
        return !(__atomic_fetch_or(top, kmer_set_detail::FLAG, __ATOMIC_RELAXED) & kmer_set_detail::FLAG);
    }

    /// Set the extensions of each k-mer to the nucleotides by which it can be extended to another k-mer of the set
    /// (in the bidirectional model, to a k-mer whose canonical form is in the set). Meant for sets created from
    /// k-mers without knowing what is next to them.
    void ComputeExtensions(bool complements) {
        const Finder find = finder();
        const int k = k_;
        const kmer_t mask = (kmer_t(1) << (2 * k)) - kmer_t(1);
        const int shift = 2 * (k - 1);
        // The k-mers are processed in small groups so that those next to them are looked up at the same time.
        constexpr size_t GROUP = 16;
        const size_t groups = (size() + GROUP - 1) / GROUP;
        const size_t parts = RangeParts(groups, size_t(Threads()) * 8, 64);
        ParallelFor(parts, [&](size_t part, int) {
            const size_t begin = (groups / parts * part + std::min(part, groups % parts)) * GROUP;
            const size_t end = std::min(size(), (groups / parts * (part + 1) + std::min(part + 1, groups % parts)) * GROUP);
            kmer_t keys[GROUP * 8];
            Lookup lookups[GROUP * 8];
            for (size_t group = begin; group < end; group += GROUP) {
                const size_t count = std::min(GROUP, end - group);
                for (size_t i = 0; i < count; ++i) {
                    const kmer_t kmer = At(kmers_.data() + group + i);
                    const kmer_t complement = complements ? ReverseComplement(kmer, k) : kmer_t(0);
                    for (unsigned c = 0; c < 4; ++c) {
                        // The k-mer followed by c and the one preceded by c, in the forms in which they are stored.
                        kmer_t next = ((kmer << 2) & mask) | kmer_t(c), previous = (kmer >> 2) | (kmer_t(c) << shift);
                        if (complements) {
                            const kmer_t next_complement = (complement >> 2) | (kmer_t(3 - c) << shift);
                            const kmer_t previous_complement = ((complement << 2) & mask) | kmer_t(3 - c);
                            if (next_complement < next) next = next_complement;
                            if (previous_complement < previous) previous = previous_complement;
                        }
                        keys[8 * i + c] = Mix(next);
                        keys[8 * i + 4 + c] = Mix(previous);
                        find.Prepare(keys[8 * i + c], lookups[8 * i + c]);
                        find.Prepare(keys[8 * i + 4 + c], lookups[8 * i + 4 + c]);
                    }
                }
                for (size_t i = 0; i < 8 * count; ++i) find.LoadRange(lookups[i]);
                for (size_t i = 0; i < count; ++i) {
                    uint8_t extensions = 0;
                    for (unsigned bit = 0; bit < 8; ++bit) extensions |= uint8_t(find.Find(lookups[8 * i + bit], keys[8 * i + bit]) != nullptr) << bit;
                    extensions_[group + i] = extensions;
                }
            }
        });
    }

    /// Copy the k-mers to a vector (in the order in which they are stored).
    std::vector<kmer_t> ToVector() const {
        std::vector<kmer_t> result;
        result.reserve(size());
        for (size_t i = 0; i < size(); ++i) result.push_back(At(kmers_.data() + i));
        return result;
    }
};

/// Collects k-mers added by several threads into a KMerSet, optionally only those added at least a given number of times.
template <typename kmer_t>
class KMerCollector {
    /// The size of a record (as kmer_set_detail::RecordSize, which is written out here because some versions of
    /// GCC refuse a call of a constexpr function template in the initializer of a static member of a class template).
    static constexpr size_t SIZE = sizeof(kmer_t) + 1;
    static constexpr size_t PARTITIONS = KMerSet<kmer_t>::PARTITIONS;
    /// The number of records of a partition which a thread keeps before passing them on (about 256 bytes).
    static constexpr size_t LOCAL_RECORDS = 256 / SIZE;
    /// The recently added records of a partition are merged into the sorted ones when their number exceeds
    /// this number and a fraction of the number of the sorted ones. The fraction is small if many of the records
    /// merged the last time were already among the sorted ones (so that the repeated k-mers do not take much
    /// memory), and large otherwise (when the recent records are needed anyway and merging them less often is faster).
    static constexpr size_t MIN_RECENT = 1024;
    static constexpr double RECENT_FRACTION_REPEATED = 0.3, RECENT_FRACTION_NEW = 1.0;

    typedef kmer_set_detail::SystemBuffer SystemBuffer;

    struct Partition {
        std::mutex mutex;
        /// The records added recently, in no order and possibly with repeated k-mers.
        SystemBuffer recent;
        /// Whether a thread is merging records into the sorted ones (only that thread may access them).
        bool merging = false;
        double recent_fraction = RECENT_FRACTION_NEW;
        /// The number of the sorted records after the last finished merge.
        size_t sorted_count = 0;
        /// The other records, sorted and with distinct k-mers, and (if counting) the numbers of the occurrences
        /// of their k-mers up to 255.
        SystemBuffer sorted;
        RawVector<uint8_t> counts;
    };

    const int k_;
    const bool counting_;
    std::vector<Partition> partitions_;

    /// Sort the given records and put those with the same k-mer together: their extensions are combined and, if
    /// counting, the numbers of their occurrences (up to 255) are stored to `counts`. Return the resulting records,
    /// which are either in their original place or in a working space of the thread (which is used again by
    /// the next call), and store their number to `distinct`.
    char *SortDistinct(SystemBuffer &added, RawVector<uint8_t> &counts, size_t &distinct) {
        using kmer_set_detail::RecordKey;
        static_assert(SIZE == kmer_set_detail::RecordSize<kmer_t>(), "the size of a record differs from RecordSize");
        static thread_local RawVector<char> space;
        const size_t added_count = added.size() / SIZE;
        char *records = kmer_set_detail::SortRecords<kmer_t>(added.data(), added_count, kmer_set_detail::Mixer<kmer_t>::BITS - KMerSet<kmer_t>::PARTITION_BITS, space);
        if (counting_) counts.resize(added_count);
        distinct = 0;
        for (size_t i = 0; i < added_count; ++i) {
            if (distinct > 0 && RecordKey<kmer_t>(records + i * SIZE) == RecordKey<kmer_t>(records + (distinct - 1) * SIZE)) {
                records[(distinct - 1) * SIZE + sizeof(kmer_t)] |= records[i * SIZE + sizeof(kmer_t)];
                if (counting_ && counts[distinct - 1] < 255) ++counts[distinct - 1];
                continue;
            }
            if (distinct != i) std::memcpy(records + distinct * SIZE, records + i * SIZE, SIZE);
            if (counting_) counts[distinct] = 1;
            ++distinct;
        }
        return records;
    }

    /// Sort the given records and merge them into the sorted records of the partition, which are kept in place.
    /// The extensions of the records with the same k-mer are put together.
    /// Return the fraction of the distinct k-mers of the given records which were not among the sorted ones.
    double Merge(Partition &partition, SystemBuffer &added) {
        using kmer_set_detail::RecordKey;
        RawVector<uint8_t> added_counts;
        size_t distinct = 0;
        char *records = SortDistinct(added, added_counts, distinct);
        const size_t old_count = partition.sorted.size() / SIZE;
        // The number of the k-mers which are not among the sorted ones. If such k-mers were rare the last time,
        // they are counted now; otherwise, all are assumed to be new, which is corrected below if needed.
        size_t fresh = distinct;
        if (partition.recent_fraction != RECENT_FRACTION_NEW) {
            const char *old = partition.sorted.data();
            for (size_t i = 0, j = 0; i < old_count && j < distinct;) {
                const kmer_t old_key = RecordKey<kmer_t>(old + i * SIZE), added_key = RecordKey<kmer_t>(records + j * SIZE);
                fresh -= old_key == added_key;
                i += !(added_key < old_key);
                j += !(old_key < added_key);
            }
        }
        // Merge from the end, so that the sorted records are moved to their new places without being overwritten.
        partition.sorted.resize((old_count + fresh) * SIZE, false);
        if (counting_) partition.counts.resize(old_count + fresh);
        char *sorted = partition.sorted.data();
        size_t i = old_count, j = distinct, out = old_count + fresh;
        while (j > 0) {
            const kmer_t added_key = RecordKey<kmer_t>(records + (j - 1) * SIZE);
            if (i > 0 && !(RecordKey<kmer_t>(sorted + (i - 1) * SIZE) < added_key)) {
                // The last sorted record is not smaller than the last added one.
                --i;
                --out;
                const bool equal = RecordKey<kmer_t>(sorted + i * SIZE) == added_key;
                if (out != i) std::memmove(sorted + out * SIZE, sorted + i * SIZE, SIZE);
                if (counting_) partition.counts[out] = partition.counts[i];
                if (equal) {
                    --j;
                    sorted[out * SIZE + sizeof(kmer_t)] |= records[j * SIZE + sizeof(kmer_t)];
                    if (counting_) partition.counts[out] = uint8_t(std::min(unsigned(partition.counts[out]) + added_counts[j], 255u));
                }
            } else {
                --j;
                --out;
                std::memcpy(sorted + out * SIZE, records + j * SIZE, SIZE);
                if (counting_) partition.counts[out] = added_counts[j];
            }
        }
        // Now the first i sorted records are in their places and the merged ones are behind a gap of out - i places,
        // one for each k-mer wrongly assumed to be new; close the gap.
        const size_t gap = out - i;
        if (gap > 0) {
            const size_t merged = old_count + fresh - out;
            std::memmove(sorted + i * SIZE, sorted + out * SIZE, merged * SIZE);
            if (counting_) std::memmove(partition.counts.data() + i, partition.counts.data() + out, merged);
            fresh -= gap;
            partition.sorted.resize((old_count + fresh) * SIZE, false);
            if (counting_) partition.counts.resize(old_count + fresh);
        }
        return distinct ? double(fresh) / distinct : 1.0;
    }
public:
    /// The records of a thread which were not passed to the collector yet.
    class Local {
        friend class KMerCollector;
        KMerCollector &collector_;
        RawVector<char> records_;
        RawVector<uint8_t> counts_;
        /// Arrays which were used for the recent records of some partitions; they are used again for other
        /// partitions (getting new memory from the system all the time would slow the threads down).
        std::vector<SystemBuffer> unused_;
    public:
        explicit Local(KMerCollector &collector) : collector_(collector), records_(PARTITIONS * LOCAL_RECORDS * SIZE), counts_(PARTITIONS) {
            std::memset(counts_.data(), 0, counts_.size());
        }
        Local(Local &&) = default;

        /// Add a k-mer (the canonical one in the bidirectional model) with the given extensions (see KMerSet).
        KMERCAMEL_ALWAYS_INLINE void Add(const kmer_t &kmer, uint8_t extensions = 0) {
            const kmer_t mixed = KMerSet<kmer_t>::Mix(kmer);
            const size_t p = KMerSet<kmer_t>::PartitionOf(mixed);
            kmer_set_detail::WriteRecord(records_.data() + (p * LOCAL_RECORDS + counts_[p]) * SIZE, mixed, extensions);
            if (++counts_[p] == LOCAL_RECORDS) collector_.Pass(*this, p);
        }

        /// Add the k-mers of the sequence, which is split at characters other than ACGT (in any case), with the
        /// extensions given by the nucleotides next to them; if complements, add the canonical k-mers.
        void AddSequence(const char *sequence, size_t length, bool complements) {
            const int k = collector_.k_;
            const kmer_t mask = (kmer_t(1) << (2 * k)) - kmer_t(1);
            const int shift = 2 * (k - 1);
            kmer_t forward = 0, backward = 0;
            size_t valid = 0;
            // The last k-mer, which waits for the nucleotide behind it, and the nucleotide before it (or -1).
            bool waiting = false;
            kmer_t waiting_forward = 0, waiting_backward = 0;
            int waiting_left = -1;
            // Add the waiting k-mer, which is followed by the given nucleotide (or by none if -1).
            auto add_waiting = [&](int right) {
                if (!complements || !(waiting_backward < waiting_forward)) {
                    Add(waiting_forward, uint8_t((right >= 0 ? 1 << right : 0) | (waiting_left >= 0 ? 16 << waiting_left : 0)));
                } else {
                    // What follows the k-mer precedes its reverse complement (complemented), and vice versa.
                    Add(waiting_backward, uint8_t((waiting_left >= 0 ? 1 << (3 - waiting_left) : 0) | (right >= 0 ? 16 << (3 - right) : 0)));
                }
                waiting = false;
            };
            for (size_t i = 0; i < length; ++i) {
                const uint8_t nucleotide = nucleotideToInt[(uint8_t)sequence[i]];
                if (nucleotide >= 4) {
                    if (waiting) add_waiting(-1);
                    valid = 0;
                    continue;
                }
                if (waiting) add_waiting(nucleotide);
                const int left = int(kmer_set_detail::Low64(forward >> shift) & 3);
                forward = ((forward << 2) | kmer_t(nucleotide)) & mask;
                backward = (backward >> 2) | (kmer_t(3 ^ nucleotide) << shift);
                if (++valid >= size_t(k)) {
                    waiting = true;
                    waiting_forward = forward;
                    waiting_backward = backward;
                    waiting_left = valid > size_t(k) ? left : -1;
                }
            }
            if (waiting) add_waiting(-1);
        }

        /// Add the k-mers of the given sequence of the collection (the canonical ones if complements), without extensions.
        void AddPackedSequence(const PackedSequences &sequences, size_t index, bool complements) {
            const int k = collector_.k_;
            const size_t length = sequences.length(index);
            if (length < size_t(k)) return;
            const kmer_t mask = (kmer_t(1) << (2 * k)) - kmer_t(1);
            const int shift = 2 * (k - 1);
            const uint64_t position = sequences.offset(index);
            kmer_t forward = sequences.kmer<kmer_t>(position, k);
            kmer_t backward = ReverseComplement(forward, k);
            Add(complements && backward < forward ? backward : forward);
            for (size_t i = k; i < length; ++i) {
                const unsigned nucleotide = sequences.at(position + i);
                forward = ((forward << 2) | kmer_t(nucleotide)) & mask;
                backward = (backward >> 2) | (kmer_t(3 ^ nucleotide) << shift);
                Add(complements && backward < forward ? backward : forward);
            }
        }

        /// Pass all records of the thread to the collector.
        void Flush() {
            for (size_t p = 0; p < PARTITIONS; ++p) {
                if (counts_[p]) collector_.Pass(*this, p);
            }
        }
    };

    /// If counting, the numbers of occurrences of the k-mers are kept (see Finish).
    KMerCollector(int k, bool counting) : k_(k), counting_(counting), partitions_(PARTITIONS) {}

    /// Move the records of the given partition kept by the thread to the collector.
    void Pass(Local &local, size_t p) {
        Partition &partition = partitions_[p];
        const size_t bytes = size_t(local.counts_[p]) * SIZE;
        local.counts_[p] = 0;
        SystemBuffer added;
        {
            std::lock_guard<std::mutex> lock(partition.mutex);
            // The number of the recent records for which they get merged.
            const size_t limit = std::max(MIN_RECENT, size_t(partition.sorted_count * partition.recent_fraction));
            if (partition.recent.capacity() == 0) {
                // A new array for the recent records: one of those kept by the thread, or one of the needed capacity.
                if (!local.unused_.empty()) {
                    partition.recent = std::move(local.unused_.back());
                    local.unused_.pop_back();
                } else {
                    partition.recent.reserve((limit + LOCAL_RECORDS) * SIZE);
                }
            }
            const size_t before = partition.recent.size();
            partition.recent.resize(before + bytes, true);
            std::memcpy(partition.recent.data() + before, local.records_.data() + p * LOCAL_RECORDS * SIZE, bytes);
            if (partition.merging || partition.recent.size() / SIZE < limit) return;
            partition.merging = true;
            added = std::move(partition.recent);
        }
        const double fresh = Merge(partition, added);
        // Keep the array for another partition.
        added.resize(0, false);
        if (local.unused_.size() < 2) local.unused_.push_back(std::move(added));
        std::lock_guard<std::mutex> lock(partition.mutex);
        partition.merging = false;
        partition.recent_fraction = fresh >= 0.9 ? RECENT_FRACTION_NEW : RECENT_FRACTION_REPEATED;
        partition.sorted_count = partition.sorted.size() / SIZE;
    }

    /// Return the set of the added k-mers which were added at least min_count times (which may be more than one
    /// only if counting). All records must have been passed to the collector, which cannot be used afterwards.
    KMerSet<kmer_t> Finish(unsigned min_count = 1) {
        using kmer_set_detail::RecordKey;
        const unsigned needed = counting_ ? min_count : 1;
        // If counting, the numbers of the occurrences of the k-mers of the recent records (once these are sorted).
        std::vector<RawVector<uint8_t>> recent_counts(counting_ ? PARTITIONS : 0);
        // Call visit(k-mer, extensions, occurrences) for the k-mers of the partition in the increasing order,
        // given that its recent records are sorted and have distinct k-mers: these are merged with the sorted ones.
        auto for_each = [&](size_t p, auto &&visit) {
            const Partition &partition = partitions_[p];
            const char *sorted = partition.sorted.data(), *recent = partition.recent.data();
            const size_t sorted_count = partition.sorted.size() / SIZE, recent_count = partition.recent.size() / SIZE;
            const uint8_t *sorted_counts = counting_ ? partition.counts.data() : nullptr;
            const uint8_t *added_counts = counting_ ? recent_counts[p].data() : nullptr;
            size_t i = 0, j = 0;
            // While there are records of both kinds, the next k-mer is taken from the sorted records, from the recent
            // ones, or from both; this is computed without branches, which could not be predicted.
            while (i < sorted_count && j < recent_count) {
                const char *sorted_record = sorted + i * SIZE, *recent_record = recent + j * SIZE;
                const kmer_t a = RecordKey<kmer_t>(sorted_record), b = RecordKey<kmer_t>(recent_record);
                const unsigned from_sorted = !(b < a), from_recent = !(a < b);
                const unsigned extensions = (uint8_t(sorted_record[sizeof(kmer_t)]) & (0u - from_sorted)) | (uint8_t(recent_record[sizeof(kmer_t)]) & (0u - from_recent));
                unsigned occurrences = 1;
                if (counting_) occurrences = std::min((sorted_counts[i] & (0u - from_sorted)) + (added_counts[j] & (0u - from_recent)), 255u);
                visit(from_sorted ? a : b, uint8_t(extensions), occurrences);
                i += from_sorted;
                j += from_recent;
            }
            for (; i < sorted_count; ++i) {
                visit(RecordKey<kmer_t>(sorted + i * SIZE), uint8_t(sorted[i * SIZE + sizeof(kmer_t)]), counting_ ? unsigned(sorted_counts[i]) : 1u);
            }
            for (; j < recent_count; ++j) {
                visit(RecordKey<kmer_t>(recent + j * SIZE), uint8_t(recent[j * SIZE + sizeof(kmer_t)]), counting_ ? unsigned(added_counts[j]) : 1u);
            }
        };
        // First, the recent records of each partition are sorted, which gives the numbers of the k-mers of
        // the partitions. Then the set is filled by merging the sorted and the recent records of each partition
        // (so the k-mers are never in the memory twice).
        std::vector<size_t> sizes(PARTITIONS);
        ParallelFor(PARTITIONS, [&](size_t p, int) {
            Partition &partition = partitions_[p];
            if (!partition.recent.empty()) {
                RawVector<uint8_t> counts;
                size_t distinct = 0;
                const char *records = SortDistinct(partition.recent, counts, distinct);
                if (records != partition.recent.data()) std::memcpy(partition.recent.data(), records, distinct * SIZE);
                // (The array of the recent records may be much larger than what is used of it.)
                partition.recent.resize(distinct * SIZE, false);
                partition.recent.shrink_to_fit();
                if (counting_) recent_counts[p] = std::move(counts);
            }
            if (needed <= 1 && (partition.sorted.empty() || partition.recent.empty())) {
                sizes[p] = (partition.sorted.size() + partition.recent.size()) / SIZE;
                return;
            }
            size_t size = 0;
            for_each(p, [&](const kmer_t &, uint8_t, unsigned occurrences) { size += occurrences >= needed; });
            sizes[p] = size;
        });
#ifdef KMERCAMEL_KMER_SET_STATS
        auto stats_start = std::chrono::steady_clock::now();
#endif
        KMerSet<kmer_t> set(k_, sizes, [&](size_t p, kmer_t *kmers, uint8_t *extensions) {
            for_each(p, [&](const kmer_t &kmer, uint8_t kmer_extensions, unsigned occurrences) {
                if (occurrences < needed) return;
                *kmers++ = kmer;
                *extensions++ = kmer_extensions;
            });
            Partition &partition = partitions_[p];
            const bool by_malloc = (partition.sorted.capacity() && !partition.sorted.mapped()) || (partition.recent.capacity() && !partition.recent.mapped());
            partition.sorted.clear();
            partition.recent.clear();
            partition.counts.clear();
            if (counting_) recent_counts[p].clear();
            return by_malloc;
        });
#ifdef KMERCAMEL_KMER_SET_STATS
        std::cerr << " (of which creating the set " << std::chrono::duration<double>(std::chrono::steady_clock::now() - stats_start).count() << " s)";
#endif
        return set;
    }
};

/// Return the set of the k-mers of the given FASTA or FASTQ file which occur there at least min_frequency times
/// (the set of the canonical ones if complements), with their extensions.
/// The file is read and its k-mers are collected by several threads.
template <typename kmer_t>
KMerSet<kmer_t> KMerSetFromFasta(gzFile file, int k, bool complements, unsigned min_frequency = 1) {
    KMerCollector<kmer_t> collector(k, min_frequency > 1);
    std::vector<typename KMerCollector<kmer_t>::Local> locals;
    locals.reserve(Threads());
    for (int i = 0; i < Threads(); ++i) locals.emplace_back(collector);
    struct Chunk {
        RawVector<char> text;
        size_t size = 0;
    };
    FastaChunkSource source(file);
    // The buffers of the processed chunks are used again.
    std::mutex buffers_mutex;
    std::vector<RawVector<char>> buffers;
    OrderedPipeline<Chunk> pipeline;
    pipeline.produce = [&](Chunk &chunk) {
        {
            std::lock_guard<std::mutex> lock(buffers_mutex);
            if (!buffers.empty()) {
                chunk.text = std::move(buffers.back());
                buffers.pop_back();
            }
        }
        chunk.size = source.next(chunk.text);
        return chunk.size > 0;
    };
    pipeline.transform = [&](Chunk &chunk, int thread) {
        FastaReader reader(chunk.text.data(), chunk.size);
        FastaReader::Record record;
        while (reader.next(record)) locals[thread].AddSequence(record.sequence, record.length, complements);
        std::lock_guard<std::mutex> lock(buffers_mutex);
        buffers.push_back(std::move(chunk.text));
    };
#ifdef KMERCAMEL_KMER_SET_STATS
    auto stats_start = std::chrono::steady_clock::now();
    auto stats_since = [&]() {
        double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - stats_start).count();
        stats_start = std::chrono::steady_clock::now();
        return seconds;
    };
#endif
    pipeline.Run();
#ifdef KMERCAMEL_KMER_SET_STATS
    std::cerr << "  k-mer set: reading and adding " << stats_since() << " s";
#endif
    ParallelFor(locals.size(), [&](size_t i, int) { locals[i].Flush(); });
    // (What was needed only for reading is released before the set is created.)
    locals.clear();
    buffers.clear();
    KMerSet<kmer_t> set = collector.Finish(min_frequency);
#ifdef KMERCAMEL_KMER_SET_STATS
    std::cerr << ", finishing " << stats_since() << " s" << std::endl;
#endif
    return set;
}

/// Return the set of the k-mers of the given sequences (the set of the canonical ones if complements), without extensions.
template <typename kmer_t>
KMerSet<kmer_t> KMerSetFromSequences(const PackedSequences &sequences, int k, bool complements) {
    KMerCollector<kmer_t> collector(k, false);
    std::vector<typename KMerCollector<kmer_t>::Local> locals;
    locals.reserve(Threads());
    for (int i = 0; i < Threads(); ++i) locals.emplace_back(collector);
    const size_t count = sequences.size();
    const size_t parts = RangeParts(count, size_t(Threads()) * 8, 256);
    ParallelFor(parts, [&](size_t part, int thread) {
        const size_t begin = count / parts * part + std::min(part, count % parts);
        const size_t end = count / parts * (part + 1) + std::min(part + 1, count % parts);
        for (size_t i = begin; i < end; ++i) locals[thread].AddPackedSequence(sequences, i, complements);
    });
    ParallelFor(locals.size(), [&](size_t i, int) { locals[i].Flush(); });
    locals.clear();
    return collector.Finish();
}

/// Return the set of the given k-mers (which are expected to be canonical in the bidirectional model).
/// Their extensions are the nucleotides by which they can be extended to another k-mer of the set.
template <typename kmer_t>
KMerSet<kmer_t> KMerSetFromVector(const std::vector<kmer_t> &kmers, int k, bool complements) {
    KMerCollector<kmer_t> collector(k, false);
    std::vector<typename KMerCollector<kmer_t>::Local> locals;
    locals.reserve(Threads());
    for (int i = 0; i < Threads(); ++i) locals.emplace_back(collector);
    const size_t count = kmers.size();
    const size_t parts = RangeParts(count, size_t(Threads()) * 8, size_t(1) << 12);
    ParallelFor(parts, [&](size_t part, int thread) {
        const size_t begin = count / parts * part + std::min(part, count % parts);
        const size_t end = count / parts * (part + 1) + std::min(part + 1, count % parts);
        for (size_t i = begin; i < end; ++i) locals[thread].Add(kmers[i]);
    });
    ParallelFor(locals.size(), [&](size_t i, int) { locals[i].Flush(); });
    locals.clear();
    KMerSet<kmer_t> set = collector.Finish();
    set.ComputeExtensions(complements);
    return set;
}
