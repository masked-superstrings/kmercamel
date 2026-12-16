#pragma once

#include "global.h"
#include "global_sparse.h"
#include "kmers.h"

/// Return the length of the cycle cover which lower bounds the superstring length.
inline size_t LowerBoundLength(const PackedSequences &simplitigs, int k, bool complements) {
    auto cycle_cover = OverlapHamiltonianPath(simplitigs, k, complements, true);
    WriteLog("Finished 2. part: Hamiltonian path.");
    size_t n = simplitigs.size();
    size_t res = simplitigs.total_length() * (1 + complements);
    // Sum the overlaps over the edges of the cycle cover in the overlap graph, i.e., over the ends where the strings
    // of the vertices end: these are all ends in the bidirectional model and the right ends in the unidirectional one.
    for (size_t end = complements ? 0 : n; end < 2 * n; ++end) {
        if (!cycle_cover.is_free(end)) res -= cycle_cover.overlap(end);
    }
    res /= (1 + complements);
    WriteLog("Finished 3. part: lower bound = " + std::to_string(res) + ".");
    return res;
}

/// Same as LowerBoundLength for the given k-mers: they are first joined to simplitigs, which are among the joins
/// with the largest overlap selected by the greedy computation of the cycle cover. The k-mers are released.
template <typename kmer_t, typename kh_wrapper_t>
size_t LowerBoundLengthSparse(kh_wrapper_t, std::vector<kmer_t> &kMers, int k, bool complements) {
    PackedSequences simplitigs = SimplitigsFromKMers(kMers, k, complements);
    return LowerBoundLength(simplitigs, k, complements);
}
