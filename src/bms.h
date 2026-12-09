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

/// Read unitigs from the given FASTA file.
/// If abundances is not null, also read the abundance of each unitig from its header.
/// The input is not checked to actually consist of unitigs; only that each sequence is over ACGT and has length at least k.
inline PackedSequences ReadUnitigs(std::string &path, int k, RawVector<int64_t> *abundances) {
    PackedSequences unitigs;
    gzFile fp = OpenFile(path);
    try {
        FastaReader reader(fp);
        FastaReader::Record record;
        while (reader.next(record)) {
            if (record.length < (size_t)k) {
                throw std::invalid_argument("sequence '" + std::string(record.name, record.name_length) + "' is shorter than k");
            }
            if (!unitigs.append(record.sequence, record.length)) {
                throw std::invalid_argument("sequence '" + std::string(record.name, record.name_length) + "' contains a non-ACGT character");
            }
            if (abundances != nullptr) {
                abundances->push_back(ParseUnitigAbundance(record.comment, record.comment_length));
            }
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

/// Write the BMS components for the superstring given by the joins of the unitigs forming a path in the overlap graph.
/// If reverse complements are considered, only one of the two complementary paths is output (as in SuperstringFromPath).
/// The abundances (if abundancesf is not null) are output in the order of the unitigs in the superstring.
/// Return the length of the superstring.
inline size_t BMSFromPath(const SimplitigJoins &joins, const PackedSequences &unitigs, const int k, const bool complements,
                          std::ostream &superstringf, std::ostream &maskf, std::ostream &joinsf,
                          const RawVector<int64_t> *abundances, std::ostream *abundancesf) {
    using greedy_detail::OutputBuffer;
    OutputBuffer superstring_out(superstringf), mask_out(maskf), joins_out(joinsf);
    std::optional<OutputBuffer> abundances_out;
    if (abundancesf != nullptr) abundances_out.emplace(*abundancesf);
    size_t length = 0;
    ForEachSimplitigOnPath(joins, complements, [&](size_t index, bool reversed, int previous_overlap, int next_overlap) {
        size_t unitig_length = unitigs.length(index);
        size_t kmer_count = unitig_length - k + 1;
        // All nucleotides are printed except for those overlapping with the next unitig.
        size_t printed = unitig_length - std::max(next_overlap, 0);
        greedy_detail::DecodeSimplitig(unitigs, index, reversed, 0, printed,
                                       superstring_out.reserve(printed, greedy_detail::DECODE_OVERRUN));
        mask_out.fill('1', kmer_count);
        mask_out.fill('0', printed - kmer_count);
        joins_out.put(previous_overlap == k - 1 ? '1' : '0');
        joins_out.fill('0', printed - 1);
        if (abundancesf != nullptr) {
            char number[24];
            size_t digits = bms_detail::FormatInteger((*abundances)[index], number);
            number[digits++] = '\n';
            std::memcpy(abundances_out->reserve(digits), number, digits);
        }
        length += printed;
    }, &unitigs);
    superstring_out.put('\n');
    mask_out.put('\n');
    joins_out.put('\n');
    return length;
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
    size_t length = BMSFromPath(joins, unitigs, k, complements, superstringf, maskf, joinsf, abundances, abundancesf);
    WriteLog("Finished 3. part: BMS (l=" + std::to_string(length) + ").");
    return length;
}
