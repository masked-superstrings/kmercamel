#pragma once

#include <vector>
#include <string>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <stdexcept>
#include "kmers.h"
#include "parser.h"
#include "local.h"
#include "khash_utils.h"
#include "sequences.h"
#include "compact_sequences.h"
#include "fasta_reader.h"

// Simplitigs are stored as PackedSequences, i.e., consecutively with two bits per nucleotide.
// The memory-efficient variant of the greedy algorithm uses CompactSequences instead.

/// Return the number of k-mers in the given simplitig.
inline size_t kmers_in_simplitig(const PackedSequences &simplitigs, size_t index, int k) {
    return simplitigs.length(index) - k + 1;
}

/// Return the simplitigs given as strings; meant mainly for tests.
inline PackedSequences simplitigs_from_strings(const std::vector<std::string> &sequences) {
    PackedSequences simplitigs;
    for (const std::string &sequence : sequences) {
        if (!simplitigs.append(sequence)) throw std::invalid_argument("sequence '" + sequence + "' contains a non-ACGT character");
    }
    return simplitigs;
}

/// Call consumer(k-mer) for each k-mer of each simplitig.
template <typename kmer_t, typename ConsumerF>
void for_each_simplitig_kmer(kmer_t, const PackedSequences &simplitigs, int k, ConsumerF &&consumer) {
    const kmer_t mask = (kmer_t(1) << (2 * k)) - kmer_t(1);
    for (size_t index = 0; index < simplitigs.size(); ++index) {
        size_t length = simplitigs.length(index);
        if (length < (size_t)k) continue;
        uint64_t position = simplitigs.offset(index);
        kmer_t kmer = simplitigs.kmer<kmer_t>(position, k);
        consumer(kmer);
        for (size_t i = k; i < length; ++i) {
            kmer = ((kmer << 2) | kmer_t(simplitigs.at(position + i))) & mask;
            consumer(kmer);
        }
    }
}

template <typename kmer_t, typename kh_S_t, typename kh_wrapper_t>
void fill_kmers(kh_S_t *kmers, kh_wrapper_t wrapper, kmer_t kmer_type, const PackedSequences &simplitigs, int k) {
    for_each_simplitig_kmer(kmer_type, simplitigs, k, [&](kmer_t kmer) {
        int ret;
        wrapper.kh_put_to_set(kmers, kmer, &ret);
    });
}

template <typename kmer_t>
std::vector<kmer_t> simplitigs_to_kmer_vec(kmer_t kmer_type, const PackedSequences &simplitigs, int k, size_t length_estimate) {
    std::vector<kmer_t> result;
    result.reserve(length_estimate);
    for_each_simplitig_kmer(kmer_type, simplitigs, k, [&](kmer_t kmer) { result.push_back(kmer); });
    return result;
}

/// Append the simplitigs of the records of the reader to the given collection (PackedSequences or CompactSequences).
/// Sequences are split at characters other than ACGT (in any case) and the parts shorter than k are skipped,
/// i.e., the k-mers of the simplitigs are those of the records.
template <typename SequencesT>
void append_simplitigs(FastaReader &reader, int k, SequencesT &simplitigs) {
    FastaReader::Record record;
    while (reader.next(record)) {
        if (record.length < (size_t)k) continue;
        if (simplitigs.append(record.sequence, record.length)) continue;
        // There is a character other than ACGT.
        size_t begin = 0;
        for (size_t i = 0; i <= record.length; ++i) {
            if (i < record.length && nucleotideToInt[(uint8_t)record.sequence[i]] < 4) continue;
            if (i - begin >= (size_t)k) simplitigs.append(record.sequence + begin, i - begin);
            begin = i + 1;
        }
    }
}

/// Read the simplitigs (or unitigs) from the given FASTA file (see append_simplitigs).
/// The input is not checked to actually consist of simplitigs.
inline PackedSequences simplitigs_from_fasta(std::string &path, int k) {
    PackedSequences simplitigs;
    auto read_records = [k](FastaReader &reader, PackedSequences &result) { append_simplitigs(reader, k, result); };
    gzFile fp = OpenFile(path);
    try {
        if (Threads() > 1) {
            // One thread at a time reads (and decompresses) the file and the others parse the records.
            ReadFastaInChunks<PackedSequences>(fp, read_records, [&](PackedSequences &chunk) { simplitigs.append(chunk); });
        } else {
            FastaReader reader(fp);
            read_records(reader, simplitigs);
        }
    } catch (...) {
        gzclose(fp);
        throw;
    }
    gzclose(fp);
    simplitigs.shrink_to_fit();
    return simplitigs;
}

/// As simplitigs_from_fasta, but for the memory-efficient variant of the greedy algorithm.
inline CompactSequences compact_simplitigs_from_fasta(std::string &path, int k) {
    CompactSequences simplitigs(k);
    ReadFromFasta(path, [&](FastaReader &reader) { append_simplitigs(reader, k, simplitigs); });
    simplitigs.finish();
    return simplitigs;
}

template <bool complements, typename kmer_t, typename kh_S_t, typename kh_wrapper_t>
inline uint8_t simplitig_right_rev_extension(kmer_t &forward, kmer_t &backward, kh_S_t *kMers, kh_wrapper_t &wrapper, int k) {
    bool forward_direction = true;
    if constexpr (!complements) {
        forward_direction = (backward == kmer_t(-1));
    }
    kmer_t mask = (kmer_t(1) << (k << 1)) - kmer_t(1);
    kmer_t forward_base = (forward << 2) & mask;
    kmer_t backward_base = backward >> 2;
    for (kmer_t ext = 0; ext < kmer_t(4); ++ext) {
        kmer_t next_forward = forward_base | (kmer_t(3) ^ ext);
        kmer_t next_backward = backward_base | (ext << (((k - 1) << 1)));
        kmer_t canonical;
        if constexpr (complements) {
            canonical = (next_forward <= next_backward) ? next_forward : next_backward;
        } else {
            canonical = (forward_direction) ? next_forward : next_backward;
        }
        auto key = wrapper.kh_get_from_set(kMers, canonical);
        if(key != kh_end(kMers)) {
            if constexpr (complements) {
                backward = next_backward;
                forward = next_forward;
            } else {
                if (forward_direction) forward = next_forward;
                else backward = next_backward;
            }
            wrapper.kh_del_from_set(kMers, key);
            return ext;
        }
    }
    return -1;
}

/// Find the next simplitig and return its nucleotides (encoded as 0 to 3) in the given vector.
/// Also remove the used k-mers from kMers.
/// If complements are true, it is expected that kMers only contain one k-mer from a complementary pair.
/// The second vector is used as a working space.
template <bool complements, typename kmer_t, typename kh_S_t, typename kh_wrapper_t>
void next_simplitig(kh_S_t *kMers, kh_wrapper_t wrapper, kmer_t begin, int k,
                    std::vector<uint8_t> &simplitig, std::vector<uint8_t> &left_extensions) {
     // Maintain the first and last k-mer in the simplitig.
    kmer_t last = begin, first = begin;
    kmer_t last_complement = ReverseComplement(begin, k);
    kmer_t first_complement = last_complement;
    if constexpr (!complements) {
        first_complement = last_complement = kmer_t(-1);
    }
    eraseKMer(kMers, wrapper, last, k, complements);
    // The right extensions are collected in the simplitig behind a place for the initial k-mer.
    simplitig.clear();
    simplitig.resize(k);
    while (true) {
        uint8_t ext = simplitig_right_rev_extension<complements>(last, last_complement, kMers, wrapper, k);
        // No right extension found.
        if (ext == uint8_t(-1)) break;
        // Extend the simplitig to the right.
        simplitig.push_back(3 ^ ext);
    }
    left_extensions.clear();
    while(true) {
        uint8_t ext = simplitig_right_rev_extension<complements>(first_complement, first, kMers,  wrapper, k);
        // No left extension found.
        if (ext == uint8_t(-1)) break;
        // Extend the simplitig to the left.
        left_extensions.push_back(ext);
    }
    for (int i = 0; i < k; ++i) simplitig[i] = (uint8_t)(uint64_t)AtIndex(begin, k, i);
    // The left extensions are in the reversed order.
    std::reverse(left_extensions.begin(), left_extensions.end());
    simplitig.insert(simplitig.begin(), left_extensions.begin(), left_extensions.end());
}

template <typename kmer_t, typename kh_S_t, typename kh_wrapper_t>
PackedSequences get_simplitigs(kh_S_t *kMers, kh_wrapper_t wrapper, kmer_t _, int k, bool complements) {
    size_t lastIndex = 0;
    PackedSequences simplitigs;
    std::vector<uint8_t> simplitig, left_extensions;
    while(true) {
        kmer_t begin = nextKMer(kMers, _, lastIndex);
        // No more k-mers.
        if (begin == kmer_t(-1)) break;
        if (complements) next_simplitig<true>(kMers, wrapper, begin, k, simplitig, left_extensions);
        else next_simplitig<false>(kMers, wrapper, begin, k, simplitig, left_extensions);
        simplitigs.append_codes(simplitig.data(), simplitig.size());
    }
    simplitigs.shrink_to_fit();
    return simplitigs;
}
