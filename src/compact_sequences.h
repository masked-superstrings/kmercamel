#pragma once

// Data structures of the memory-efficient variant of the global greedy algorithm (see global_compact.h). They take
// close to the least possible space, their memory is obtained directly from the system, and they grow without having
// a second copy of the data in memory.

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "sequences.h"

#if defined(__unix__) || defined(__APPLE__)
#define KMERCAMEL_HAS_MMAP
#include <sys/mman.h>
#endif

/// An array of a fixed size whose elements are initially zero. Its memory is obtained directly from the system (where
/// supported), so parts which were not accessed yet take no memory, and it is returned as soon as the array is released.
template <typename T>
class MappedArray {
    static_assert(std::is_trivially_copyable<T>::value, "MappedArray requires a trivially copyable type");
    T *data_ = nullptr;
    size_t size_ = 0;
public:
    MappedArray() = default;
    explicit MappedArray(size_t size) : size_(size) {
        if (size_ == 0) return;
#ifdef KMERCAMEL_HAS_MMAP
        void *memory = mmap(nullptr, bytes(), PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (memory == MAP_FAILED) throw std::bad_alloc();
        AdviseHugePages(memory, bytes());
#else
        void *memory = std::calloc(size_, sizeof(T));
        if (memory == nullptr) throw std::bad_alloc();
#endif
        data_ = static_cast<T *>(memory);
    }
    MappedArray(const MappedArray &) = delete;
    MappedArray &operator=(const MappedArray &) = delete;
    MappedArray(MappedArray &&other) noexcept : data_(other.data_), size_(other.size_) {
        other.data_ = nullptr;
        other.size_ = 0;
    }
    MappedArray &operator=(MappedArray &&other) noexcept {
        if (this != &other) {
            release();
            std::swap(data_, other.data_);
            std::swap(size_, other.size_);
        }
        return *this;
    }
    ~MappedArray() { release(); }

    /// Return the memory to the system; the array is empty afterwards.
    void release() {
        if (data_ != nullptr) {
#ifdef KMERCAMEL_HAS_MMAP
            munmap(static_cast<void *>(data_), bytes());
#else
            std::free(static_cast<void *>(data_));
#endif
        }
        data_ = nullptr;
        size_ = 0;
    }

    T *data() { return data_; }
    const T *data() const { return data_; }
    size_t size() const { return size_; }
    size_t bytes() const { return size_ * sizeof(T); }
    T &operator[](size_t index) { return data_[index]; }
    const T &operator[](size_t index) const { return data_[index]; }
};

/// An array of integers with the given number of bits (at most 64) which are initially zero.
class PackedIntegers {
    MappedArray<uint64_t> words_;
    size_t size_ = 0;
    unsigned width_ = 1;
    uint64_t mask_ = 1;
public:
    PackedIntegers() = default;
    PackedIntegers(size_t size, unsigned width)
            : words_(size_t((__uint128_t(size) * width + 63) / 64) + 1), size_(size), width_(width),
              mask_(width < 64 ? (uint64_t(1) << width) - 1 : ~uint64_t(0)) {}

    size_t size() const { return size_; }
    unsigned width() const { return width_; }
    KMERCAMEL_ALWAYS_INLINE uint64_t get(size_t index) const {
        const uint64_t bit = uint64_t(index) * width_;
        const uint64_t *words = words_.data() + (bit >> 6);
        const unsigned shift = bit & 63;
        return ((words[0] >> shift) | ((words[1] << 1) << (63 - shift))) & mask_;
    }
    KMERCAMEL_ALWAYS_INLINE void set(size_t index, uint64_t value) {
        const uint64_t bit = uint64_t(index) * width_;
        uint64_t *words = words_.data() + (bit >> 6);
        const unsigned shift = bit & 63;
        words[0] = (words[0] & ~(mask_ << shift)) | (value << shift);
        if (shift + width_ > 64) words[1] = (words[1] & ~(mask_ >> (64 - shift))) | (value >> (64 - shift));
    }
    /// Bring the integer to the cache.
    KMERCAMEL_ALWAYS_INLINE void prefetch(size_t index) const {
        KMERCAMEL_PREFETCH(words_.data() + ((uint64_t(index) * width_) >> 6));
    }
};

/// A sequence of non-negative integers which takes about 2 + log2(1 + their average) bits per integer and
/// provides also their prefix sums, so it serves both for the integers and for positions given by them.
///
/// The integers are split into segments of 4096 consecutive ones, and the prefix sums within each segment are stored in
/// the Elias-Fano representation: with a suitable number l of low bits, the l low bits of each prefix sum are stored
/// directly, and the remaining high bits h_0 <= h_1 <= ... are given by a bitvector with ones at the positions h_i + i.
/// The positions of every 64th one in the bitvector are stored for finding the i-th one quickly.
class CompactIntegers {
public:
    /// The number of integers which are read at once by `block_sums`.
    static constexpr size_t BLOCK = 64;
    /// The integers and their total sum have to be smaller than this number.
    static constexpr uint64_t MAX_SUM = uint64_t(1) << 63;
private:
    static constexpr size_t SEGMENT_BLOCKS = 64, SEGMENT = SEGMENT_BLOCKS * BLOCK;
    /// The positions of the ones take 16 bits each: the bitvector has less than 4 * (SEGMENT + 1) bits.
    static constexpr size_t SAMPLES_PER_WORD = 4, SAMPLE_WORDS = SEGMENT_BLOCKS / SAMPLES_PER_WORD;
    static constexpr unsigned MAX_LOW_BITS = 56;

    struct Segment {
        /// The positions of every 64th one of the bitvector, the low bits, and the bitvector.
        std::unique_ptr<uint64_t[]> words;
        /// The sum of all integers before the segment.
        uint64_t before = 0;
        uint32_t low_bits = 0;
        /// The first word of the bitvector.
        uint32_t high_begin = 0;

        KMERCAMEL_ALWAYS_INLINE size_t sample(size_t block) const {
            return (words[block / SAMPLES_PER_WORD] >> (16 * (block % SAMPLES_PER_WORD))) & 0xFFFF;
        }
        KMERCAMEL_ALWAYS_INLINE uint64_t low(size_t index) const {
            // (There are at least two words behind the low bits.)
            const size_t bit = index * low_bits;
            const uint64_t *place = words.get() + SAMPLE_WORDS + (bit >> 6);
            const unsigned shift = bit & 63;
            return ((place[0] >> shift) | ((place[1] << 1) << (63 - shift))) & ((uint64_t(1) << low_bits) - 1);
        }
        const uint64_t *high() const { return words.get() + high_begin; }
    };
    std::vector<Segment> segments_;
    /// The integers which are not in a segment yet.
    std::vector<uint64_t> pending_;
    size_t size_ = 0;
    uint64_t sum_ = 0, pending_sum_ = 0;

    void AddSegment() {
        const size_t count = pending_.size();
        Segment segment;
        segment.before = sum_ - pending_sum_;
        // One more low bit takes `count` bits and halves the number of zeros in the bitvector.
        unsigned low_bits = 0;
        while (low_bits < MAX_LOW_BITS && (pending_sum_ >> (low_bits + 1)) > count) ++low_bits;
        const size_t low_words = ((count + 1) * low_bits + 63) / 64;
        const size_t high_words = (count + (pending_sum_ >> low_bits)) / 64 + 1;
        segment.low_bits = low_bits;
        segment.high_begin = SAMPLE_WORDS + low_words;
        // (One more word is there for reading two words at once behind the last low bits.)
        segment.words.reset(new uint64_t[SAMPLE_WORDS + low_words + high_words + 1]());
        uint64_t *samples = segment.words.get(), *low = samples + SAMPLE_WORDS, *high = low + low_words;
        uint64_t before = 0;
        for (size_t i = 0; i <= count; ++i) {
            if (low_bits) {
                const uint64_t value = before & ((uint64_t(1) << low_bits) - 1);
                const size_t bit = i * low_bits;
                const unsigned shift = bit & 63;
                low[bit >> 6] |= value << shift;
                if (shift + low_bits > 64) low[(bit >> 6) + 1] |= value >> (64 - shift);
            }
            const uint64_t position = (before >> low_bits) + i;
            high[position >> 6] |= uint64_t(1) << (position & 63);
            if (i % BLOCK == 0 && i < SEGMENT) {
                samples[i / BLOCK / SAMPLES_PER_WORD] |= position << (16 * (i / BLOCK % SAMPLES_PER_WORD));
            }
            if (i < count) before += pending_[i];
        }
        segments_.push_back(std::move(segment));
        pending_.clear();
        pending_sum_ = 0;
    }
public:
    void push_back(uint64_t value) {
        if (value >= MAX_SUM - sum_) throw std::overflow_error("too large numbers in a compact sequence of integers");
        pending_.push_back(value);
        ++size_;
        sum_ += value;
        pending_sum_ += value;
        if (pending_.size() == SEGMENT) AddSegment();
    }
    /// Has to be called after adding the last integer and before accessing any of them.
    void finish() {
        if (!pending_.empty()) AddSegment();
        std::vector<uint64_t>().swap(pending_);
        segments_.shrink_to_fit();
    }

    size_t size() const { return size_; }
    /// The sum of all integers.
    uint64_t sum() const { return sum_; }

    /// The number of blocks of BLOCK consecutive integers (the last one may be smaller).
    size_t blocks() const { return (size_ + BLOCK - 1) / BLOCK; }
    /// For each integer of the given block, store the sum of all integers before it; behind them, store the sum of all
    /// integers up to the last one of the block (i.e., at most BLOCK + 1 numbers in total).
    /// Return the number of integers in the block.
    KMERCAMEL_ALWAYS_INLINE size_t block_sums(size_t block, uint64_t *sums) const {
        const Segment &segment = segments_[block / SEGMENT_BLOCKS];
        const size_t count = size_ - block * BLOCK < BLOCK ? size_ - block * BLOCK : BLOCK;
        const uint64_t *high = segment.high();
        size_t index = block % SEGMENT_BLOCKS * BLOCK;
        const size_t position = segment.sample(block % SEGMENT_BLOCKS);
        size_t word = position >> 6;
        uint64_t ones = high[word] & (~uint64_t(0) << (position & 63));
        for (size_t i = 0; i <= count; ++i, ++index) {
            while (ones == 0) ones = high[++word];
            sums[i] = segment.before + (((uint64_t(word) * 64 + __builtin_ctzll(ones) - index) << segment.low_bits) | segment.low(index));
            ones &= ones - 1;
        }
        return count;
    }

    struct Item {
        /// The integer and the sum of all integers before it.
        uint64_t value, before;
    };
    Item get(size_t index) const {
        const Segment &segment = segments_[index / SEGMENT];
        const uint64_t *high = segment.high();
        const size_t in_segment = index % SEGMENT;
        const size_t position = segment.sample(in_segment / BLOCK);
        size_t word = position >> 6;
        uint64_t ones = high[word] & (~uint64_t(0) << (position & 63));
        // Skip the ones of the preceding integers of the block.
        unsigned skipped = in_segment % BLOCK;
        for (unsigned count; (count = __builtin_popcountll(ones)) <= skipped; ones = high[++word]) skipped -= count;
        for (; skipped > 0; --skipped) ones &= ones - 1;
        const uint64_t first = ((uint64_t(word) * 64 + __builtin_ctzll(ones) - in_segment) << segment.low_bits) | segment.low(in_segment);
        ones &= ones - 1;
        while (ones == 0) ones = high[++word];
        const uint64_t second = ((uint64_t(word) * 64 + __builtin_ctzll(ones) - in_segment - 1) << segment.low_bits) | segment.low(in_segment + 1);
        return {second - first, segment.before + first};
    }
    uint64_t operator[](size_t index) const { return get(index).value; }

    /// Bring what is needed for accessing the integer to the cache; the second step should follow the first one after
    /// a while, and so should the access follow the second step.
    KMERCAMEL_ALWAYS_INLINE void prefetch_first(size_t index) const {
        KMERCAMEL_PREFETCH(segments_[index / SEGMENT].words.get() + index % SEGMENT / BLOCK / SAMPLES_PER_WORD);
    }
    KMERCAMEL_ALWAYS_INLINE void prefetch_second(size_t index) const {
        const Segment &segment = segments_[index / SEGMENT];
        const size_t in_segment = index % SEGMENT;
        KMERCAMEL_PREFETCH(segment.high() + (segment.sample(in_segment / BLOCK) >> 6));
        KMERCAMEL_PREFETCH(segment.words.get() + SAMPLE_WORDS + (in_segment * segment.low_bits >> 6));
    }
};

/// A collection of nucleotide sequences as PackedSequences but in a space close to two bits per nucleotide also for short
/// sequences: their lengths take about 2 + log2(1 + average of (length - min_length)) bits per sequence.
/// The nucleotides are in blocks of a fixed size, so the collection grows without being copied.
/// All sequences have to be appended (and `finish` called) before any of them is accessed.
class CompactSequences {
    /// Each block has one more word, which is a copy of the first word of the next block.
    std::vector<MappedArray<uint64_t>> blocks_;
    unsigned block_bits_;
    uint64_t block_mask_;
    /// The lengths of the sequences minus min_length_.
    CompactIntegers lengths_;
    size_t min_length_;
    uint64_t total_ = 0;
    /// The nucleotides behind the last complete word (in the top bits; the other bits are zero).
    uint64_t last_word_ = 0;

    void StoreWord(size_t index, uint64_t word) {
        const size_t block = index >> block_bits_, in_block = index & block_mask_;
        while (block >= blocks_.size()) blocks_.emplace_back((size_t(1) << block_bits_) + 1);
        blocks_[block][in_block] = word;
        if (in_block == 0 && block > 0) blocks_[block - 1][size_t(1) << block_bits_] = word;
    }
    /// Append up to 32 nucleotides given in the top bits of the word, whose other bits are zero.
    KMERCAMEL_ALWAYS_INLINE void AppendWord(uint64_t word, unsigned count) {
        const unsigned filled = total_ & 31;
        last_word_ |= word >> (2 * filled);
        if (filled + count >= 32) {
            StoreWord(total_ >> 5, last_word_);
            last_word_ = filled ? word << (64 - 2 * filled) : 0;
        }
        total_ += count;
    }
    KMERCAMEL_ALWAYS_INLINE const uint64_t *WordAt(uint64_t index) const {
        return blocks_[index >> block_bits_].data() + (index & block_mask_);
    }
public:
    /// The number of sequences whose offsets are read at once by `block_offsets`.
    static constexpr size_t BLOCK = CompactIntegers::BLOCK;

    /// The length of each sequence has to be at least the given one. The nucleotides are stored in blocks of 2^block_bits
    /// words (the memory of a block is not used until there is something to store).
    explicit CompactSequences(size_t min_length = 0, unsigned block_bits = 23)
            : block_bits_(block_bits), block_mask_((uint64_t(1) << block_bits) - 1), min_length_(min_length) {}

    /// Append a sequence given as characters.
    /// If it contains a character not in ACGTacgt, nothing is appended and false is returned.
    bool append(const char *sequence, size_t length) {
        if (length < min_length_) throw std::invalid_argument("a sequence shorter than the minimum length");
        const uint64_t total_before = total_, last_word_before = last_word_;
        uint64_t invalid = 0;
        size_t i = 0;
        for (; i + 32 <= length; i += 32) AppendWord(sequences_detail::pack32(sequence + i, invalid), 32);
        if (i < length) {
            // The rest is followed by A's, which are encoded by zeros.
            char padded[32];
            std::memset(padded, 'A', sizeof(padded));
            std::memcpy(padded, sequence + i, length - i);
            AppendWord(sequences_detail::pack32(padded, invalid), length - i);
        }
        if (invalid) {
            total_ = total_before;
            last_word_ = last_word_before;
            return false;
        }
        lengths_.push_back(length - min_length_);
        return true;
    }
    bool append(const std::string &sequence) { return append(sequence.data(), sequence.size()); }

    /// Has to be called after appending the last sequence and before accessing any of them.
    void finish() {
        StoreWord(total_ >> 5, last_word_);
        // (A word behind the last one is accessed as well, but its value does not matter.)
        StoreWord((total_ >> 5) + 1, 0);
        lengths_.finish();
    }

    /// The number of sequences.
    size_t size() const { return lengths_.size(); }
    bool empty() const { return size() == 0; }
    /// The total number of nucleotides.
    uint64_t total_length() const { return total_; }

    SequencePlace place(size_t index) const {
        const CompactIntegers::Item item = lengths_.get(index);
        return {item.before + uint64_t(index) * min_length_, size_t(item.value) + min_length_};
    }
    uint64_t offset(size_t index) const { return place(index).offset; }
    size_t length(size_t index) const { return place(index).length; }

    /// The number of blocks of BLOCK consecutive sequences (the last one may be smaller).
    size_t blocks() const { return lengths_.blocks(); }
    /// Store the offsets of the sequences of the given block and the offset behind the last of them (i.e., at most
    /// BLOCK + 1 numbers in total); return the number of sequences in the block.
    KMERCAMEL_ALWAYS_INLINE size_t block_offsets(size_t block, uint64_t *offsets) const {
        const size_t count = lengths_.block_sums(block, offsets);
        for (size_t i = 0; i <= count; ++i) offsets[i] += (uint64_t(block) * BLOCK + i) * min_length_;
        return count;
    }

    /// Return the length (1 to 32) nucleotides starting at the given position as an integer (the last one in the two lowest bits).
    KMERCAMEL_ALWAYS_INLINE uint64_t get64(uint64_t position, unsigned length) const {
        const uint64_t *words = WordAt(position >> 5);
        const unsigned shift = (position & 31) << 1;
        const uint64_t x = (words[0] << shift) | ((words[1] >> 1) >> (63 - shift));
        return x >> (64 - 2 * length);
    }

    /// Write the nucleotides at [position, position + length) as upper-case characters.
    /// Up to 31 more characters may be written behind them.
    void decode_overrunning(uint64_t position, size_t length, char *out) const {
        for (size_t i = 0; i < length; i += 32) {
            const unsigned count = length - i < 32 ? length - i : 32;
            sequences_detail::unpack32(get64(position + i, count) << (64 - 2 * count), out + i);
        }
    }
    /// Write the reverse complement of the nucleotides at [position, position + length) as upper-case characters.
    /// Up to 31 more characters may be written behind them.
    void decode_reverse_complement_overrunning(uint64_t position, size_t length, char *out) const {
        size_t i = 0;
        for (; i + 32 <= length; i += 32) {
            sequences_detail::unpack32(sequences_detail::reverse_complement(get64(position + length - i - 32, 32)), out + i);
        }
        if (i < length) sequences_detail::unpack32(sequences_detail::reverse_complement(get64(position, length - i)), out + i);
    }

    /// Bring what is needed for finding the place of the sequence to the cache in two steps (see CompactIntegers).
    KMERCAMEL_ALWAYS_INLINE void prefetch_place_first(size_t index) const { lengths_.prefetch_first(index); }
    KMERCAMEL_ALWAYS_INLINE void prefetch_place_second(size_t index) const { lengths_.prefetch_second(index); }
    /// Bring the beginning and the end of the sequence at the given place to the cache.
    KMERCAMEL_ALWAYS_INLINE void prefetch(const SequencePlace &place) const {
        KMERCAMEL_PREFETCH(WordAt(place.offset >> 5));
        KMERCAMEL_PREFETCH(WordAt((place.offset + place.length) >> 5));
    }

    /// Return the given sequence as a string.
    std::string to_string(size_t index, bool reverse_complement = false) const {
        const SequencePlace found = place(index);
        std::string result(found.length + 31, 'N');
        if (reverse_complement) decode_reverse_complement_overrunning(found.offset, found.length, &result[0]);
        else decode_overrunning(found.offset, found.length, &result[0]);
        result.resize(found.length);
        return result;
    }
};
