#pragma once

#include <vector>
#include <string>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cctype>

#include "kmers.h"
#include "parser.h"
#include "sequences.h"
#include "fasta_reader.h"
#include "simplitigs.h"
#include "global.h"
#include "global_compact.h"

/// BMS (BiGreedy Masked Superstring) storage format, see Note S6 of the KmerCamel paper.
/// A BMS archive is computed from unitigs and consists of:
///  - the BiGreedy superstring S (plain text over ACGT),
///  - the default min-one mask M of S (plain text over 01),
///  - the bitvector J of unitig joins (plain text over 01), with J[i] = 1 iff a unitig occurrence starts at i
///    and the last k-mer of the previous unitig is S[i-1..i+k-2], i.e., the two unitigs are merged by a (k-1)-overlap,
///  - optionally, the abundances of the unitigs in the order in which they appear in S.
/// Reordered and reoriented unitigs are decoded by splitting S into the maximal runs of ones in M,
/// extending each run by k-1 characters, and splitting these simplitigs at the ones in J.

namespace bms_detail {
    inline bool IsSpace(char c) { return std::isspace((unsigned char)c); }

    /// Find the first occurrence of the tag which starts a whitespace-separated token; return its end or nullptr.
    inline const char *FindTag(const char *comment, size_t length, const char *tag, size_t tag_length) {
        const char *end = comment + length;
        for (const char *position = comment; position + tag_length <= end; ++position) {
            position = static_cast<const char *>(std::memchr(position, tag[0], end - position - tag_length + 1));
            if (position == nullptr) return nullptr;
            if (std::memcmp(position, tag, tag_length) == 0 && (position == comment || IsSpace(position[-1]))) {
                return position + tag_length;
            }
        }
        return nullptr;
    }

    /// Write the number in decimal to the buffer (of at least 21 characters) and return the number of characters.
    inline size_t FormatInteger(int64_t value, char *buffer) {
        char digits[20];
        size_t count = 0;
        uint64_t magnitude = value < 0 ? ~uint64_t(value) + 1 : uint64_t(value);
        do {
            digits[count++] = char('0' + magnitude % 10);
            magnitude /= 10;
        } while (magnitude);
        size_t length = 0;
        if (value < 0) buffer[length++] = '-';
        while (count) buffer[length++] = digits[--count];
        return length;
    }
}

/// Parse the abundance of a unitig from its FASTA header comment and return it multiplied by 10 and rounded.
/// The abundance is taken from the `ka:f:` tag (Logan), or from the `km:f:` tag (BCALM) if there is no `ka:f:` tag.
inline int64_t ParseUnitigAbundance(const char *comment, size_t length) {
    const char *end = comment + length;
    for (const char *tag : {"ka:f:", "km:f:"}) {
        const char *start = bms_detail::FindTag(comment, length, tag, 5);
        if (start == nullptr) continue;
        // The common case of a non-negative decimal number with at most 14 digits before and one digit after the decimal
        // point, for which the result is given directly by the digits (and equals the one of the general case below).
        const char *position = start;
        int64_t result = 0;
        while (position < end && position - start < 14 && *position >= '0' && *position <= '9') {
            result = 10 * result + (*position++ - '0');
        }
        if (position > start) {
            if (position == end || bms_detail::IsSpace(*position)) return 10 * result;
            if (*position == '.' && position + 1 < end && position[1] >= '0' && position[1] <= '9' &&
                (position + 2 == end || bms_detail::IsSpace(position[2]))) {
                return 10 * result + (position[1] - '0');
            }
        }
        // The general case.
        std::string token(start, end);
        char *token_end;
        double value = std::strtod(token.c_str(), &token_end);
        if (token_end == token.c_str() || !(*token_end == '\0' || bms_detail::IsSpace(*token_end)) || !std::isfinite(value)) {
            throw std::invalid_argument("invalid abundance value in header comment '" + std::string(comment, length) + "'");
        }
        return std::llround(value * 10);
    }
    throw std::invalid_argument("no abundance tag (ka:f: or km:f:) in header comment '" + std::string(comment, length) + "'");
}

inline int64_t ParseUnitigAbundance(const std::string &comment) {
    return ParseUnitigAbundance(comment.data(), comment.size());
}

/// Append the unitigs of the records of the reader to the given collection (PackedSequences or CompactSequences) and,
/// if abundances is not null, also their abundances from the headers to the given sequence of numbers.
template <typename SequencesT, typename AbundancesT>
void AppendUnitigs(FastaReader &reader, int k, SequencesT &unitigs, AbundancesT *abundances) {
    FastaReader::Record record;
    while (reader.next(record)) {
        if (record.length < (size_t)k) {
            throw std::invalid_argument("sequence '" + std::string(record.name, record.name_length) + "' is shorter than k");
        }
        if (!unitigs.append(record.sequence, record.length)) {
            throw std::invalid_argument("sequence '" + std::string(record.name, record.name_length) + "' contains a non-ACGT character");
        }
        if (abundances != nullptr) {
            const int64_t abundance = ParseUnitigAbundance(record.comment, record.comment_length);
            if (std::is_same<AbundancesT, CompactIntegers>::value && abundance < 0) {
                throw std::invalid_argument("sequence '" + std::string(record.name, record.name_length) +
                                            "' has a negative abundance, which the memory-efficient variant does not support");
            }
            abundances->push_back(abundance);
        }
    }
}

/// Read unitigs from the given FASTA file.
/// If abundances is not null, also read the abundance of each unitig from its header.
/// The input is not checked to actually consist of unitigs; only that each sequence is over ACGT and has length at least k.
inline PackedSequences ReadUnitigs(std::string &path, int k, RawVector<int64_t> *abundances) {
    PackedSequences unitigs;
    gzFile fp = OpenFile(path);
    try {
        if (Threads() > 1) {
            // One thread at a time reads (and decompresses) the file and the others parse the records.
            struct Chunk {
                PackedSequences unitigs;
                RawVector<int64_t> abundances;
            };
            ReadFastaInChunks<Chunk>(fp,
                    [&](FastaReader &reader, Chunk &chunk) {
                        AppendUnitigs(reader, k, chunk.unitigs, abundances != nullptr ? &chunk.abundances : nullptr);
                    },
                    [&](Chunk &chunk) {
                        unitigs.append(chunk.unitigs);
                        if (abundances == nullptr) return;
                        const size_t before = abundances->size();
                        abundances->resize(before + chunk.abundances.size());
                        if (!chunk.abundances.empty()) {
                            std::memcpy(abundances->data() + before, chunk.abundances.data(), chunk.abundances.size() * sizeof(int64_t));
                        }
                    });
        } else {
            FastaReader reader(fp);
            AppendUnitigs(reader, k, unitigs, abundances);
        }
    } catch (...) {
        gzclose(fp);
        throw;
    }
    gzclose(fp);
    unitigs.shrink_to_fit();
    if (abundances != nullptr) abundances->shrink_to_fit();
    return unitigs;
}

/// As above but for the memory-efficient variant.
inline CompactSequences ReadUnitigs(std::string &path, int k, CompactIntegers *abundances) {
    CompactSequences unitigs(k);
    ReadFromFasta(path, [&](FastaReader &reader) { AppendUnitigs(reader, k, unitigs, abundances); });
    unitigs.finish();
    if (abundances != nullptr) abundances->finish();
    return unitigs;
}

namespace bms_detail {
    /// The buffers for the components of a BMS archive; the one for the abundances may be null.
    struct ComponentBuffers {
        OutputBuffer &superstring, &mask, &joins;
        OutputBuffer *abundances;
    };

    /// Write the parts of the BMS components for the unitig at the given place, which may be reverse complemented,
    /// given its overlaps with the previous and the next unitig of the superstring (or -1).
    template <typename SequencesT>
    inline void WriteUnitig(const SequencesT &unitigs, const SequencePlace &unitig, bool reversed, int previous_overlap,
                            int next_overlap, int64_t abundance, int k, ComponentBuffers &out,
                            greedy_detail::SuperstringStatistics &statistics) {
        const size_t kmer_count = unitig.length - k + 1;
        // All nucleotides are printed except for those overlapping with the next unitig.
        const size_t printed = unitig.length - std::max(next_overlap, 0);
        greedy_detail::DecodeSimplitig(unitigs, unitig, reversed, 0, printed,
                                       out.superstring.reserve(printed, greedy_detail::DECODE_OVERRUN));
        out.mask.fill('1', kmer_count);
        out.mask.fill('0', printed - kmer_count);
        statistics.mask.Add(true, kmer_count);
        statistics.mask.Add(false, printed - kmer_count);
        out.joins.put(previous_overlap == k - 1 ? '1' : '0');
        out.joins.fill('0', printed - 1);
        if (out.abundances != nullptr) {
            char number[24];
            size_t digits = FormatInteger(abundance, number);
            number[digits++] = '\n';
            std::memcpy(out.abundances->reserve(digits), number, digits);
        }
        statistics.length += printed;
    }

    /// Finish the superstring, the mask, and the joins, and write the log.
    inline void FinishComponents(std::ostream &superstringf, std::ostream &maskf, std::ostream &joinsf,
                                 const greedy_detail::SuperstringStatistics &statistics) {
        superstringf.put('\n');
        maskf.put('\n');
        joinsf.put('\n');
        WriteLog("Finished 3. part: BMS (l=" + std::to_string(statistics.length) + ", ones=" + std::to_string(statistics.mask.ones) +
                 ", runs=" + std::to_string(statistics.mask.runs) + ").");
    }
}

/// Write the BMS components for the superstring given by the joins of the unitigs forming a path in the overlap graph.
/// If reverse complements are considered, only one of the two complementary paths is output (as in SuperstringFromPath).
/// The abundances (if abundancesf is not null) are output in the order of the unitigs in the superstring.
/// Return the length of the superstring.
inline size_t BMSFromPath(const SimplitigJoins &joins, const PackedSequences &unitigs, const int k, const bool complements,
                          std::ostream &superstringf, std::ostream &maskf, std::ostream &joinsf,
                          const RawVector<int64_t> *abundances, std::ostream *abundancesf) {
    using greedy_detail::OutputBuffer;
    /// The results for a part of the path.
    typedef greedy_detail::SuperstringStatistics Part;
    const SimplitigPath path(joins, complements);
    // Write the components for the unitigs at the given positions of the path.
    auto format = [&](size_t begin, size_t end, bms_detail::ComponentBuffers out, Part &part) {
        path.ForEach(begin, end, [&](size_t index, bool reversed, int previous_overlap, int next_overlap) {
            bms_detail::WriteUnitig(unitigs, unitigs.place(index), reversed, previous_overlap, next_overlap,
                                    out.abundances != nullptr ? (*abundances)[index] : 0, k, out, part);
        }, &unitigs);
    };
    Part total;
    if (greedy_detail::WritePathInBatches(unitigs)) {
        // The threads prepare the output for consecutive parts of the path, which is then written in order.
        std::vector<std::ostream *> streams{&superstringf, &maskf, &joinsf};
        if (abundancesf != nullptr) streams.push_back(abundancesf);
        greedy_detail::WriteInBatches<Part>(path.size(), greedy_detail::PathBatchSize(unitigs), streams,
                [&](size_t begin, size_t end, std::vector<OutputBuffer> &buffers, Part &part) {
                    format(begin, end, {buffers[0], buffers[1], buffers[2], abundancesf != nullptr ? &buffers[3] : nullptr}, part);
                },
                [&](Part &part, std::vector<OutputBuffer> &) {
                    total.length += part.length;
                    total.mask.Append(part.mask);
                });
    } else {
        OutputBuffer superstring_out(superstringf), mask_out(maskf), joins_out(joinsf);
        std::optional<OutputBuffer> abundances_out;
        if (abundancesf != nullptr) abundances_out.emplace(*abundancesf);
        format(0, path.size(), {superstring_out, mask_out, joins_out, abundancesf != nullptr ? &*abundances_out : nullptr}, total);
    }
    bms_detail::FinishComponents(superstringf, maskf, joinsf, total);
    return total.length;
}

/// Compute the BMS archive components from the given unitigs using the global greedy algorithm (BiGreedy).
/// If complements are provided, treat k-mer and its complement as identical.
inline size_t BMS(const PackedSequences &unitigs, int k, bool complements,
                  std::ostream &superstringf, std::ostream &maskf, std::ostream &joinsf,
                  const RawVector<int64_t> *abundances, std::ostream *abundancesf) {
    if (unitigs.empty()) {
        throw std::invalid_argument("input cannot be empty");
    }
    auto joins = OverlapHamiltonianPath(unitigs, k, complements);
    WriteLog("Finished 2. part: Hamiltonian path.");
    return BMSFromPath(joins, unitigs, k, complements, superstringf, maskf, joinsf, abundances, abundancesf);
}

/// As above but by the memory-efficient variant of the global greedy algorithm (see CompactGreedyJoiner), which uses
/// a single thread. The superstring may be different, as ties are broken in a different way.
inline size_t BMS(const CompactSequences &unitigs, int k, bool complements,
                  std::ostream &superstringf, std::ostream &maskf, std::ostream &joinsf,
                  const CompactIntegers *abundances, std::ostream *abundancesf) {
    greedy_detail::CompactGreedyJoiner joiner(unitigs, k, complements);
    joiner.Compute();
    WriteLog("Finished 2. part: Hamiltonian path.");
    greedy_detail::SuperstringStatistics statistics;
    {
        OutputBuffer superstring_out(superstringf), mask_out(maskf), joins_out(joinsf);
        std::optional<OutputBuffer> abundances_out;
        if (abundancesf != nullptr) abundances_out.emplace(*abundancesf);
        bms_detail::ComponentBuffers out{superstring_out, mask_out, joins_out, abundancesf != nullptr ? &*abundances_out : nullptr};
        joiner.ForEachOnPath([&](size_t index, const SequencePlace &unitig, bool reversed, int previous_overlap, int next_overlap) {
            bms_detail::WriteUnitig(unitigs, unitig, reversed, previous_overlap, next_overlap,
                                    out.abundances != nullptr ? int64_t((*abundances)[index]) : 0, k, out, statistics);
        }, abundancesf != nullptr ? abundances : nullptr);
    }
    bms_detail::FinishComponents(superstringf, maskf, joinsf, statistics);
    return statistics.length;
}

namespace bms_detail {
    /// Reads the first line of a stream, without the line end, in blocks.
    class LineReader {
        std::istream &in_;
        std::string name_;
        bool ended_ = false;
    public:
        LineReader(std::istream &in, std::string name) : in_(in), name_(std::move(name)) {}
        /// Read up to capacity characters of the line and return their number, which is smaller only at the end of the line.
        size_t read(char *buffer, size_t capacity) {
            if (ended_ || capacity == 0) return 0;
            in_.read(buffer, (std::streamsize)capacity);
            size_t count = in_.gcount();
            if (in_.bad()) throw std::runtime_error("error reading the " + name_);
            for (char line_end : {'\n', '\r'}) {
                const char *found = static_cast<const char *>(std::memchr(buffer, line_end, count));
                if (found != nullptr) count = found - buffer;
            }
            if (count < capacity) ended_ = true;
            return count;
        }
    };

    /// Reads whitespace-separated integers from a stream in blocks.
    class IntegerReader {
        std::istream &in_;
        std::string name_;
        std::vector<char> buffer_;
        size_t position_ = 0, size_ = 0;

        /// Return the next character (without consuming it), or EOF at the end of the stream.
        int peek() {
            if (position_ == size_) {
                if (!in_) return EOF;
                in_.read(buffer_.data(), (std::streamsize)buffer_.size());
                size_ = in_.gcount();
                position_ = 0;
                if (in_.bad()) throw std::runtime_error("error reading the " + name_);
                if (size_ == 0) return EOF;
            }
            return (unsigned char)buffer_[position_];
        }
    public:
        IntegerReader(std::istream &in, std::string name) : in_(in), name_(std::move(name)), buffer_(1 << 16) {}
        /// Read the next integer; return false if there are only whitespace characters left.
        bool next(int64_t &value) {
            int c;
            while ((c = peek()) != EOF && IsSpace((char)c)) ++position_;
            if (c == EOF) return false;
            bool negative = c == '-';
            if (negative) {
                ++position_;
                c = peek();
            }
            uint64_t magnitude = 0;
            int digits = 0;
            while (c != EOF && c >= '0' && c <= '9') {
                magnitude = 10 * magnitude + (c - '0');
                ++digits;
                ++position_;
                c = peek();
            }
            if (digits == 0 || digits > 18 || (c != EOF && !IsSpace((char)c))) {
                throw std::invalid_argument("invalid number in the " + name_);
            }
            value = negative ? -(int64_t)magnitude : (int64_t)magnitude;
            return true;
        }
    };

    /// Return the first position in [from, to) at which the mask is one, or to.
    /// Only the lowest bits of the characters are used, which distinguish '0' and '1'.
    inline size_t FindMaskOne(const char *mask, size_t from, size_t to) {
        constexpr uint64_t LOWEST_BITS = 0x0101010101010101ULL;
#if !defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
        for (; from + 8 <= to; from += 8) {
            uint64_t m;
            std::memcpy(&m, mask + from, 8);
            uint64_t found = m & LOWEST_BITS;
            if (found) return from + (__builtin_ctzll(found) >> 3);
        }
#endif
        while (from < to && !(mask[from] & 1)) ++from;
        return from;
    }

    /// Return the first position in [from, to) at which the mask is zero or the joins are one, or to.
    inline size_t FindUnitigEnd(const char *mask, const char *joins, size_t from, size_t to) {
        constexpr uint64_t LOWEST_BITS = 0x0101010101010101ULL;
#if !defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
        for (; from + 8 <= to; from += 8) {
            uint64_t m, j;
            std::memcpy(&m, mask + from, 8);
            std::memcpy(&j, joins + from, 8);
            uint64_t found = (~m | j) & LOWEST_BITS;
            if (found) return from + (__builtin_ctzll(found) >> 3);
        }
#endif
        while (from < to && (mask[from] & 1) && !(joins[from] & 1)) ++from;
        return from;
    }

    /// Write an abundance multiplied by 10 as a decimal number with one digit after the decimal point
    /// to the buffer (of at least 23 characters) and return the number of characters.
    inline size_t FormatAbundance(int64_t value, char *buffer) {
        uint64_t magnitude = value < 0 ? ~uint64_t(value) + 1 : uint64_t(value);
        size_t length = 0;
        if (value < 0) buffer[length++] = '-';
        length += FormatInteger(int64_t(magnitude / 10), buffer + length);
        buffer[length++] = '.';
        buffer[length++] = char('0' + magnitude % 10);
        return length;
    }
}

/// Decode the unitigs from the components of a BMS archive and write them in FASTA, in the order and orientation
/// in which they appear in the superstring: each maximal run of ones in the mask, split before the ones in the joins,
/// gives one unitig, which consists of the characters at the run and the next k-1 characters of the superstring.
/// The unitigs are numbered from 0 in the headers; if abundancesf is not null, the headers contain also
/// the abundances (multiplied by 10 in the archive) in the `ka:f:` tag.
/// The archive is decoded in a single pass and is not checked to be valid, except for the superstring, the mask
/// and the joins being of the same length and the number of abundances being the number of unitigs.
/// Return the number of unitigs.
inline size_t BMSToUnitigs(std::istream &superstringf, std::istream &maskf, std::istream &joinsf,
                           std::istream *abundancesf, int k, std::ostream &of, size_t block_size = size_t(1) << 20) {
    using namespace bms_detail;
    const size_t tail = k - 1;
    LineReader superstring_in(superstringf, "superstring"), mask_in(maskf, "mask"), joins_in(joinsf, "joins");
    std::optional<IntegerReader> abundances_in;
    if (abundancesf != nullptr) abundances_in.emplace(*abundancesf, "abundances");
    const std::invalid_argument different_lengths("the superstring, the mask, and the joins have different lengths");
    // The current block of the mask and the joins, and the superstring from the start of the block,
    // including the k-1 characters behind it if there are any.
    std::vector<char> mask(block_size), joins(block_size), superstring(block_size + tail);
    size_t superstring_size = 0;
    greedy_detail::OutputBuffer out(of);
    size_t unitigs = 0;
    // Whether the last unitig continues behind the current position.
    bool open = false;

    auto start_unitig = [&]() {
        char header[64];
        size_t length = 0;
        header[length++] = '>';
        length += FormatInteger((int64_t)unitigs, header + length);
        if (abundances_in) {
            int64_t abundance;
            if (!abundances_in->next(abundance)) throw std::invalid_argument("there are fewer abundances than unitigs");
            std::memcpy(header + length, " ka:f:", 6);
            length += 6;
            length += FormatAbundance(abundance, header + length);
        }
        header[length++] = '\n';
        std::memcpy(out.reserve(length), header, length);
        ++unitigs;
        open = true;
    };
    // Finish the last unitig by the k-1 characters starting at the given position of the block (fewer if the superstring ends).
    auto finish_unitig = [&](size_t position) {
        size_t length = std::min(tail, superstring_size - position);
        char *place = out.reserve(length + 1);
        std::memcpy(place, superstring.data() + position, length);
        place[length] = '\n';
        open = false;
    };

    while (true) {
        size_t block = mask_in.read(mask.data(), block_size);
        if (joins_in.read(joins.data(), block) != block) throw different_lengths;
        superstring_size += superstring_in.read(superstring.data() + superstring_size, block + tail - superstring_size);
        if (superstring_size < block) throw different_lengths;
        if (block == 0) break;
        for (size_t position = 0; position < block;) {
            size_t start = position;
            if (!open) {
                start = position = FindMaskOne(mask.data(), position, block);
                if (position == block) break;
                start_unitig();
                ++position;
            }
            position = FindUnitigEnd(mask.data(), joins.data(), position, block);
            std::memcpy(out.reserve(position - start), superstring.data() + start, position - start);
            if (position < block) finish_unitig(position);
        }
        // Keep the characters of the superstring behind the block.
        superstring_size -= block;
        std::memmove(superstring.data(), superstring.data() + block, superstring_size);
    }
    if (open) finish_unitig(0);
    char rest;
    if (superstring_size != 0 || superstring_in.read(&rest, 1) != 0 || joins_in.read(&rest, 1) != 0) throw different_lengths;
    int64_t abundance;
    if (abundances_in && abundances_in->next(abundance)) throw std::invalid_argument("there are more abundances than unitigs");
    return unitigs;
}
