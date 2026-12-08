#pragma once

#include <vector>
#include <string>
#include <iostream>
#include <stdexcept>
#include <cstdint>
#include <cstdlib>
#include <cmath>
#include <cctype>

#include "kmers.h"
#include "parser.h"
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

/// Parse the abundance of a unitig from its FASTA header comment and return it multiplied by 10 and rounded.
/// The abundance is taken from the `ka:f:` tag (Logan), or from the `km:f:` tag (BCALM) if there is no `ka:f:` tag.
int64_t ParseUnitigAbundance(const std::string &comment) {
    for (const std::string tag : {"ka:f:", "km:f:"}) {
        size_t pos = 0;
        while ((pos = comment.find(tag, pos)) != std::string::npos) {
            // The tag must start a whitespace-separated token.
            if (pos == 0 || std::isspace((unsigned char)comment[pos - 1])) {
                const char *start = comment.c_str() + pos + tag.size();
                char *end;
                double value = std::strtod(start, &end);
                if (end == start || !(*end == '\0' || std::isspace((unsigned char)*end)) || !std::isfinite(value)) {
                    throw std::invalid_argument("invalid abundance value in header comment '" + comment + "'");
                }
                return std::llround(value * 10);
            }
            pos += tag.size();
        }
    }
    throw std::invalid_argument("no abundance tag (ka:f: or km:f:) in header comment '" + comment + "'");
}

/// Read unitigs from the given FASTA file.
/// If abundances is not null, also read the abundance of each unitig from its header.
/// The input is not checked to actually consist of unitigs; only that each sequence is over ACGT and has length at least k.
std::vector<simplitig_t> ReadUnitigs(std::string &path, int k, std::vector<int64_t> *abundances) {
    std::vector<simplitig_t> unitigs;
    gzFile fp = OpenFile(path);
    kseq_t *seq = kseq_init(fp);
    try {
        while (kseq_read(seq) >= 0) {
            if (seq->seq.l < (size_t)k) {
                throw std::invalid_argument("sequence '" + std::string(seq->name.s) + "' is shorter than k");
            }
            for (size_t i = 0; i < seq->seq.l; ++i) {
                if (nucleotideToInt[(uint8_t)seq->seq.s[i]] > 3) {
                    throw std::invalid_argument("sequence '" + std::string(seq->name.s) + "' contains a non-ACGT character");
                }
            }
            unitigs.push_back(simplitig_from_string(seq->seq.s));
            if (abundances != nullptr) {
                abundances->push_back(ParseUnitigAbundance(seq->comment.l ? seq->comment.s : ""));
            }
        }
    } catch (...) {
        kseq_destroy(seq);
        gzclose(fp);
        throw;
    }
    kseq_destroy(seq);
    gzclose(fp);
    return unitigs;
}

std::string simplitig_to_string(const simplitig_t &simplitig) {
    std::string ret(simplitig.size() / 2, 'A');
    for (size_t i = 0; i < ret.size(); ++i) {
        ret[i] = letters[simplitig[2 * i] * 2 + simplitig[2 * i + 1]];
    }
    return ret;
}

/// Write the BMS components for the superstring given by the overlapPath path in the overlap graph of the unitigs.
/// If reverse complements are considered, only one of the two complementary paths is output (as in SuperstringFromPath).
/// The abundances (if abundancesf is not null) are output in the order of the unitigs in the superstring.
/// Return the length of the superstring.
size_t BMSFromPath(const overlapPath &hamiltonianPath, const std::vector<simplitig_t> &unitigs, const int k, const bool complements,
                   std::ostream &superstringf, std::ostream &maskf, std::ostream &joinsf,
                   const std::vector<int64_t> *abundances, std::ostream *abundancesf) {
    size_t n = unitigs.size();
    size_t vertexCount = n * (1 + complements);
    const auto &edgeFrom = hamiltonianPath.first;
    const auto &overlaps = hamiltonianPath.second;

    // Find the vertex in the overlap graph with in-degree 0.
    std::vector<bool> isStart(vertexCount, true);
    for (auto edge : edgeFrom) {
        if (edge != size_t(-1)) isStart[edge] = false;
    }
    size_t current = 0;
    for (; current < vertexCount && !isStart[current]; ++current);

    size_t length = 0;
    std::string previous;
    int overlapLength = -1; // Overlap with the previous unitig; -1 for the first unitig.
    while (true) {
        std::string unitig = simplitig_to_string(accessSimplitig(unitigs, current));
        size_t kmerCount = unitig.size() - k + 1;
        if (overlapLength < 0) {
            joinsf << std::string(kmerCount, '0');
        } else {
            // Characters of the last k-1 characters of the previous unitig that are not in the overlap.
            size_t gap = k - 1 - overlapLength;
            superstringf.write(previous.data() + previous.size() - (k - 1), gap);
            maskf << std::string(gap, '0');
            joinsf << std::string(gap, '0') << (overlapLength == k - 1 ? '1' : '0') << std::string(kmerCount - 1, '0');
            length += gap;
        }
        superstringf.write(unitig.data(), kmerCount);
        maskf << std::string(kmerCount, '1');
        length += kmerCount;
        if (abundancesf != nullptr) (*abundancesf) << (*abundances)[current % n] << '\n';
        previous = std::move(unitig);
        if (edgeFrom[current] == size_t(-1)) break;
        overlapLength = overlaps[current];
        current = edgeFrom[current];
    }
    // Print the trailing k-1 characters.
    superstringf.write(previous.data() + previous.size() - (k - 1), k - 1);
    superstringf << '\n';
    maskf << std::string(k - 1, '0') << '\n';
    joinsf << std::string(k - 1, '0') << '\n';
    length += k - 1;
    return length;
}

/// Compute the BMS archive components from the given unitigs using the global greedy algorithm (BiGreedy).
/// If complements are provided, treat k-mer and its complement as identical.
template <typename kmer_t, typename kh_wrapper_t>
size_t BMS(kh_wrapper_t wrapper, kmer_t kmerType, std::vector<simplitig_t> &unitigs, int k, bool complements,
           std::ostream &superstringf, std::ostream &maskf, std::ostream &joinsf,
           const std::vector<int64_t> *abundances, std::ostream *abundancesf) {
    if (unitigs.empty()) {
        throw std::invalid_argument("input cannot be empty");
    }
    auto hamiltonianPath = OverlapHamiltonianPath(wrapper, kmerType, unitigs, k, complements);
    WriteLog("Finished 2. part: Hamiltonian path.");
    size_t length = BMSFromPath(hamiltonianPath, unitigs, k, complements, superstringf, maskf, joinsf, abundances, abundancesf);
    WriteLog("Finished 3. part: BMS (l=" + std::to_string(length) + ").");
    return length;
}
