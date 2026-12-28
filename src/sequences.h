#pragma once

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <new>
#include <string>
#include <type_traits>
#include <utility>

#include "kmers.h"

#ifdef __linux__
#include <sys/mman.h>
#endif

/// Bring the memory at the given address to the cache.
#if defined(__GNUC__) || defined(__clang__)
#define KMERCAMEL_PREFETCH(address) __builtin_prefetch(address)
/// Bring the memory at the given address to the cache for writing to it.
#define KMERCAMEL_PREFETCH_WRITE(address) __builtin_prefetch(address, 1)
/// Functions which only prefetch have to be inlined: otherwise, the compiler may regard them as having no effect
/// and remove their calls.
#define KMERCAMEL_ALWAYS_INLINE inline __attribute__((always_inline))
#else
#define KMERCAMEL_PREFETCH(address) ((void)0)
#define KMERCAMEL_PREFETCH_WRITE(address) ((void)0)
#define KMERCAMEL_ALWAYS_INLINE inline
#endif

/// Ask the system to back the given large block of memory with huge pages if possible, which makes accessing it
/// at random places faster. This is only a hint and it does nothing on systems without such a facility.
inline void AdviseHugePages(void *memory, size_t bytes) {
#if defined(__linux__) && defined(MADV_HUGEPAGE)
    constexpr size_t HUGE_PAGE = size_t(1) << 21;
    if (bytes < 4 * HUGE_PAGE) return;
    // The advice applies to whole pages.
    uintptr_t begin = (reinterpret_cast<uintptr_t>(memory) + 4095) & ~uintptr_t(4095);
    uintptr_t end = (reinterpret_cast<uintptr_t>(memory) + bytes) & ~uintptr_t(4095);
    if (end > begin) madvise(reinterpret_cast<void *>(begin), end - begin, MADV_HUGEPAGE);
#else
    (void)memory;
    (void)bytes;
#endif
}

/// A minimal growable array of trivially copyable elements.
/// Unlike std::vector, it grows by realloc (for large arrays, this avoids having two copies in memory at once)
/// and it does not initialize the elements.
template <typename T>
class RawVector {
    static_assert(std::is_trivially_copyable<T>::value, "RawVector requires a trivially copyable type");
    T *data_ = nullptr;
    size_t size_ = 0;
    size_t capacity_ = 0;

    void reallocate(size_t capacity) {
        if (capacity == 0) {
            std::free(data_);
            data_ = nullptr;
        } else {
            T *data = static_cast<T *>(std::realloc(static_cast<void *>(data_), capacity * sizeof(T)));
            if (data == nullptr) throw std::bad_alloc();
            data_ = data;
            AdviseHugePages(data_, capacity * sizeof(T));
        }
        capacity_ = capacity;
    }
public:
    RawVector() = default;
    explicit RawVector(size_t size) { resize(size); }
    RawVector(const RawVector &) = delete;
    RawVector &operator=(const RawVector &) = delete;
    RawVector(RawVector &&other) noexcept : data_(other.data_), size_(other.size_), capacity_(other.capacity_) {
        other.data_ = nullptr;
        other.size_ = other.capacity_ = 0;
    }
    RawVector &operator=(RawVector &&other) noexcept {
        if (this != &other) {
            std::free(data_);
            data_ = other.data_;
            size_ = other.size_;
            capacity_ = other.capacity_;
            other.data_ = nullptr;
            other.size_ = other.capacity_ = 0;
        }
        return *this;
    }
    ~RawVector() { std::free(data_); }

    T *data() { return data_; }
    const T *data() const { return data_; }
    size_t size() const { return size_; }
    size_t capacity() const { return capacity_; }
    bool empty() const { return size_ == 0; }
    T &operator[](size_t index) { return data_[index]; }
    const T &operator[](size_t index) const { return data_[index]; }

    /// Make sure that the capacity is at least the given one; grow geometrically.
    void reserve(size_t capacity) {
        if (capacity > capacity_) {
            size_t grown = capacity_ + capacity_ / 2 + 16;
            reallocate(capacity > grown ? capacity : grown);
        }
    }
    /// Change the size; new elements are not initialized.
    void resize(size_t size) {
        reserve(size);
        size_ = size;
    }
    void push_back(const T &value) {
        if (size_ == capacity_) reserve(size_ + 1);
        data_[size_++] = value;
    }
    void shrink_to_fit() {
        if (capacity_ != size_) reallocate(size_);
    }
    /// Free the memory.
    void clear() {
        size_ = 0;
        reallocate(0);
    }
};

namespace sequences_detail {
    /// For each byte (i.e., four nucleotides), its four characters as they appear in memory.
    struct DecodeTable {
        uint32_t chars[256];
        DecodeTable() {
            for (int b = 0; b < 256; ++b) {
                char decoded[4];
                for (int i = 0; i < 4; ++i) decoded[i] = letters[(b >> (6 - 2 * i)) & 3];
                std::memcpy(&chars[b], decoded, 4);
            }
        }
    };
    inline const DecodeTable &decode_table() {
        static const DecodeTable table;
        return table;
    }

    inline uint64_t load64(const char *chars) {
        uint64_t x;
        std::memcpy(&x, chars, 8);
        return x;
    }

    inline uint64_t byteswap64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
        return __builtin_bswap64(x);
#else
        x = ((x & 0x00FF00FF00FF00FFULL) << 8) | ((x >> 8) & 0x00FF00FF00FF00FFULL);
        x = ((x & 0x0000FFFF0000FFFFULL) << 16) | ((x >> 16) & 0x0000FFFF0000FFFFULL);
        return (x << 32) | (x >> 32);
#endif
    }

    inline bool is_little_endian() {
        const uint16_t probe = 1;
        unsigned char first;
        std::memcpy(&first, &probe, 1);
        return first == 1;
    }

    /// Convert eight nucleotide characters (as loaded from memory) to 16 bits with the first character in the two top bits.
    /// Set some bits in invalid if any of the characters is not in ACGTacgt.
    inline uint64_t pack8(uint64_t chars, uint64_t &invalid) {
        constexpr uint64_t ones = 0x0101010101010101ULL;
        // ((c >> 1) ^ (c >> 2)) & 3 maps A, C, G, T (in both cases) to 0, 1, 2, 3.
        uint64_t codes = ((chars >> 1) ^ (chars >> 2)) & (3 * ones);
        // Validate by reconstructing the upper-case letter from the code.
        uint64_t low = codes & ones, high = (codes >> 1) & ones, both = low & high;
        uint64_t expected = (0x40 * ones) | (both ^ ones) | ((low ^ high) << 1) | (high << 2) | (both << 4);
        invalid |= (chars & (0xDF * ones)) ^ expected;
        // Gather the codes so that the first character (the lowest byte on little-endian) is the most significant.
        if (is_little_endian()) codes = byteswap64(codes);
        codes = (codes | (codes >> 6)) & 0x000F000F000F000FULL;
        codes = (codes | (codes >> 12)) & 0x000000FF000000FFULL;
        codes = (codes | (codes >> 24)) & 0xFFFFULL;
        return codes;
    }

    /// Return the reverse complement of the 32 nucleotides of the word.
    inline uint64_t reverse_complement(uint64_t word) {
        // Reverse the bytes, then the halves of each byte, and then the nucleotides of each half.
        word = byteswap64(word);
        word = ((word >> 4) & 0x0F0F0F0F0F0F0F0FULL) | ((word & 0x0F0F0F0F0F0F0F0FULL) << 4);
        word = ((word >> 2) & 0x3333333333333333ULL) | ((word & 0x3333333333333333ULL) << 2);
        return ~word;
    }

    /// Convert 32 nucleotide characters to a word with the first character in the two top bits.
    inline uint64_t pack32(const char *chars, uint64_t &invalid) {
        return (pack8(load64(chars), invalid) << 48) | (pack8(load64(chars + 8), invalid) << 32) |
               (pack8(load64(chars + 16), invalid) << 16) | pack8(load64(chars + 24), invalid);
    }

    /// Write the 32 nucleotides of the word (the first one in the two top bits) as characters.
    inline void unpack32(uint64_t word, char *chars) {
        const uint32_t *table = decode_table().chars;
        for (int i = 0; i < 8; ++i) {
            std::memcpy(chars + 4 * i, &table[(word >> (56 - 8 * i)) & 0xFF], 4);
        }
    }
}

/// The place of a sequence among all nucleotides of a collection of sequences.
struct SequencePlace {
    uint64_t offset;
    size_t length;
};

/// A collection of nucleotide sequences (such as simplitigs or unitigs) over ACGT,
/// stored consecutively in a single array with two bits per nucleotide.
class PackedSequences {
    /// Nucleotide i is stored in the word i / 32 at the bits 62 - 2 * (i % 32) and 63 - 2 * (i % 32).
    /// The array always contains one more zero word after the word with the last nucleotide.
    RawVector<uint64_t> words_;
    /// The position of the first nucleotide of each sequence, followed by the total length.
    RawVector<uint64_t> offsets_;
    uint64_t total_ = 0;

    void reserve_nucleotides(uint64_t count) {
        size_t needed = (total_ + count) / 32 + 3;
        words_.reserve(needed);
    }

    /// Append the given number (1 to 32) of nucleotides stored in the top bits of the word (other bits must be zero).
    void push_word(uint64_t word, unsigned count) {
        size_t index = total_ >> 5;
        unsigned fill = total_ & 31;
        uint64_t *words = words_.data();
        words[index] |= word >> (2 * fill);
        if (fill + count >= 32) {
            words[index + 1] = fill ? word << (64 - 2 * fill) : 0;
            words[index + 2] = 0;
        }
        total_ += count;
    }
public:
    PackedSequences() {
        words_.reserve(4);
        words_[0] = words_[1] = 0;
        offsets_.push_back(0);
    }

    /// Prepare for the given total number of nucleotides and the given number of sequences.
    /// (The memory is not used until the sequences are appended.)
    void reserve(uint64_t nucleotides, size_t sequences) {
        words_.reserve(nucleotides / 32 + 3);
        offsets_.reserve(sequences + 1);
    }

    /// The number of sequences.
    size_t size() const { return offsets_.size() - 1; }
    bool empty() const { return size() == 0; }
    /// The position of the first nucleotide of the given sequence among all nucleotides.
    uint64_t offset(size_t index) const { return offsets_[index]; }
    /// The number of nucleotides of the given sequence.
    size_t length(size_t index) const { return offsets_[index + 1] - offsets_[index]; }
    SequencePlace place(size_t index) const { return {offset(index), length(index)}; }
    /// The total number of nucleotides.
    uint64_t total_length() const { return total_; }

    /// Append a sequence given as characters.
    /// If it contains a character not in ACGTacgt, nothing is appended and false is returned.
    bool append(const char *sequence, size_t length) {
        reserve_nucleotides(length);
        const uint64_t before = total_;
        uint64_t invalid = 0;
        size_t i = 0;
        for (; i + 32 <= length; i += 32) push_word(sequences_detail::pack32(sequence + i, invalid), 32);
        // The rest: up to three groups of eight characters and less than eight characters at the end.
        uint64_t word = 0;
        unsigned count = 0;
        for (; i + 8 <= length; i += 8, count += 8) word = (word << 16) | sequences_detail::pack8(sequences_detail::load64(sequence + i), invalid);
        if (i < length) {
            const unsigned rest = length - i;
            uint64_t group;
            if (length >= 8) {
                // The last eight characters of the sequence; those before the rest were already checked.
                group = sequences_detail::pack8(sequences_detail::load64(sequence + length - 8), invalid) & ((1u << (2 * rest)) - 1);
            } else {
                char padded[8] = {'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A'};
                for (unsigned j = 0; j < rest; ++j) padded[j] = sequence[i + j];
                group = sequences_detail::pack8(sequences_detail::load64(padded), invalid) >> (16 - 2 * rest);
            }
            word = (word << (2 * rest)) | group;
            count += rest;
        }
        if (count) push_word(word << (64 - 2 * count), count);
        if (invalid) {
            truncate(before);
            return false;
        }
        offsets_.push_back(total_);
        return true;
    }
    bool append(const std::string &sequence) { return append(sequence.data(), sequence.size()); }

    /// Append all sequences of the other collection.
    void append(const PackedSequences &other) {
        const size_t count = other.size();
        if (count == 0) return;
        reserve_nucleotides(other.total_);
        const uint64_t before = total_;
        if (other.total_) {
            const size_t index = total_ >> 5, source_words = (other.total_ + 31) >> 5;
            const unsigned fill = total_ & 31;
            uint64_t *words = words_.data() + index;
            const uint64_t *source = other.words_.data();
            if (fill == 0) {
                std::memcpy(words, source, source_words * sizeof(uint64_t));
            } else {
                // The current word contains `fill` nucleotides in its top bits and zeros below them.
                uint64_t pending = words[0];
                for (size_t i = 0; i < source_words; ++i) {
                    words[i] = pending | (source[i] >> (2 * fill));
                    pending = source[i] << (64 - 2 * fill);
                }
                words[source_words] = pending;
            }
            total_ += other.total_;
            // The rest of the last word and the word behind it have to be zero.
            const size_t last = total_ >> 5;
            if ((total_ & 31) == 0) words_[last] = 0;
            words_[last + 1] = 0;
        }
        offsets_.reserve(offsets_.size() + count);
        for (size_t i = 1; i <= count; ++i) offsets_.push_back(before + other.offsets_[i]);
    }

    /// Append a sequence given as an array of nucleotides encoded as 0 to 3.
    void append_codes(const uint8_t *codes, size_t length) {
        reserve_nucleotides(length);
        size_t i = 0;
        while (i < length) {
            unsigned count = length - i < 32 ? length - i : 32;
            uint64_t word = 0;
            for (unsigned j = 0; j < count; ++j) word = (word << 2) | (codes[i + j] & 3);
            push_word(word << (64 - 2 * count), count);
            i += count;
        }
        offsets_.push_back(total_);
    }

    /// Remove the nucleotides from the given position on (which must not be before the end of the last complete sequence).
    void truncate(uint64_t position) {
        size_t index = position >> 5;
        unsigned fill = position & 31;
        words_[index] = fill ? words_[index] & ~(~0ULL >> (2 * fill)) : 0;
        words_[index + 1] = 0;
        total_ = position;
    }

    /// Release the unused memory.
    void shrink_to_fit() {
        words_.resize(total_ / 32 + 2);
        words_.shrink_to_fit();
        offsets_.shrink_to_fit();
    }

    /// Return the length (1 to 32) nucleotides starting at the given position as an integer (the last one in the two lowest bits).
    uint64_t get64(uint64_t position, unsigned length) const {
        size_t index = position >> 5;
        unsigned shift = (position & 31) << 1;
        const uint64_t *words = words_.data();
        uint64_t x = (words[index] << shift) | ((words[index + 1] >> 1) >> (63 - shift));
        return x >> (64 - 2 * length);
    }

    /// Return the nucleotide (0 to 3) at the given position.
    unsigned at(uint64_t position) const {
        return (words_[position >> 5] >> (62 - 2 * (position & 31))) & 3;
    }

    /// Return the k-mer starting at the given position.
    template <typename kmer_t>
    kmer_t kmer(uint64_t position, int k) const {
        // Take the first (k - 1) % 32 + 1 nucleotides and then always 32 at once.
        int done = (k - 1) % 32 + 1;
        kmer_t result = kmer_t(get64(position, done));
        for (; done < k; done += 32) {
            // Two shifts to avoid shifting 64-bit integers by 64 (the loop is not executed for them).
            result = kmer_t(((result << 32) << 32) | kmer_t(get64(position + done, 32)));
        }
        return result;
    }

    /// Write the nucleotides at [position, position + length) as upper-case characters.
    void decode(uint64_t position, size_t length, char *out) const {
        size_t i = 0;
        for (; i + 32 <= length; i += 32) sequences_detail::unpack32(get64(position + i, 32), out + i);
        if (i < length) {
            char buffer[32];
            unsigned rest = length - i;
            sequences_detail::unpack32(get64(position + i, rest) << (64 - 2 * rest), buffer);
            std::memcpy(out + i, buffer, rest);
        }
    }

    /// Write the reverse complement of the nucleotides at [position, position + length) as upper-case characters.
    void decode_reverse_complement(uint64_t position, size_t length, char *out) const {
        size_t i = 0;
        for (; i + 32 <= length; i += 32) {
            sequences_detail::unpack32(sequences_detail::reverse_complement(get64(position + length - i - 32, 32)), out + i);
        }
        if (i < length) {
            char buffer[32];
            unsigned rest = length - i;
            // The reverse complement of the first `rest` nucleotides ends up in the top bits of the reversed word.
            sequences_detail::unpack32(sequences_detail::reverse_complement(get64(position, rest)), buffer);
            std::memcpy(out + i, buffer, rest);
        }
    }

    /// As decode, but up to 31 more characters may be written behind the decoded ones, which makes it faster.
    void decode_overrunning(uint64_t position, size_t length, char *out) const {
        for (size_t i = 0; i < length; i += 32) {
            const unsigned count = length - i < 32 ? length - i : 32;
            sequences_detail::unpack32(get64(position + i, count) << (64 - 2 * count), out + i);
        }
    }

    /// As decode_reverse_complement, but up to 31 more characters may be written behind the decoded ones.
    void decode_reverse_complement_overrunning(uint64_t position, size_t length, char *out) const {
        size_t i = 0;
        for (; i + 32 <= length; i += 32) {
            sequences_detail::unpack32(sequences_detail::reverse_complement(get64(position + length - i - 32, 32)), out + i);
        }
        if (i < length) sequences_detail::unpack32(sequences_detail::reverse_complement(get64(position, length - i)), out + i);
    }

    /// Bring the position of the given sequence to the cache.
    KMERCAMEL_ALWAYS_INLINE void prefetch_position(size_t index) const {
        KMERCAMEL_PREFETCH(&offsets_[index]);
    }
    /// Bring the beginning and the end of the given sequence to the cache (its position should already be there).
    KMERCAMEL_ALWAYS_INLINE void prefetch(size_t index) const {
        const uint64_t *words = words_.data();
        KMERCAMEL_PREFETCH(words + (offsets_[index] >> 5));
        KMERCAMEL_PREFETCH(words + (offsets_[index + 1] >> 5));
    }

    /// Return the given sequence as a string.
    std::string to_string(size_t index, bool reverse_complement = false) const {
        std::string result(length(index), 'N');
        if (reverse_complement) decode_reverse_complement(offset(index), result.size(), &result[0]);
        else decode(offset(index), result.size(), &result[0]);
        return result;
    }
};
