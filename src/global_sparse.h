#pragma once

// The global greedy algorithm starting directly from a set of k-mers.
//
// The joins of k-mers with the largest overlap k-1 are made first and they form greedy simplitigs; these are found
// here by walking through the set of k-mers (sorted arrays with fast lookups, see kmer_set.h) from many k-mers at
// once by several threads. The remaining overlap lengths are then processed by the algorithm for simplitigs
// (global.h), which also joins the simplitigs that can still be joined with the overlap k-1.

#include <atomic>
#include <vector>

#include "global.h"
#include "kmer_set.h"

/// Provide possibility to access reverse complements as if they were in the field.
#define access(field, index) (((field).size() > (index)) ? (field)[(index)] : \
        ReverseComplement((field)[(index) - (field).size()], k))

namespace sparse_detail {

/// The number of simplitigs which a thread extends at the same time, so that the k-mers they continue with are
/// looked up in the set while the other simplitigs are processed.
#ifndef KMERCAMEL_SIMPLITIG_WALKS
#define KMERCAMEL_SIMPLITIG_WALKS 32
#endif

/// The computation of simplitigs from a set of k-mers by one thread.
///
/// A simplitig starts with a k-mer which is in no simplitig yet and is extended by one k-mer at a time to the right
/// as long as possible and then in the same way to the left; each k-mer of the set is claimed by the simplitig
/// which gets to it first, so the simplitigs of all threads are disjoint. This corresponds to joining k-mers with
/// the overlap k-1 in the order given by the walks, which never closes a cycle and, in the bidirectional model,
/// never uses a k-mer together with its reverse complement.
///
/// A simplitig is extended only by the nucleotides given by the extensions of its last k-mer (see KMerSet), i.e.,
/// to the k-mers which were next to it in the input, so usually a single k-mer has to be looked up for each
/// extension. The simplitigs are thus not maximal if two k-mers which overlap by k-1 are next to each other
/// nowhere in the input; such simplitigs are joined later (by the algorithm for simplitigs).
///
/// Looking up a k-mer means accessing a few places in the memory which are unlikely to be in the cache. Therefore,
/// the thread extends many simplitigs at once: in each round, it first finds for all of them where to look in
/// the index of the set, then where to look in the set, and only then examines the k-mers found there, so that
/// the memory is brought to the cache in the meantime. All simplitigs go through the same steps in each round,
/// which keeps the branches of the code predictable.
template <typename kmer_t>
class SimplitigWalker {
    typedef typename KMerSet<kmer_t>::Lookup Lookup;
    typedef typename KMerSet<kmer_t>::Finder Finder;

    struct Walk {
        /// Whether the simplitig is being extended to the left.
        bool left = false;
        /// The nucleotides by which the simplitig may be extended and which were not tried yet (one bit for each);
        /// they are not known (and must be found from the extensions) if the highest bit is set.
        uint8_t candidates = 0;
        /// The nucleotide which is being tried.
        uint8_t nucleotide = 0;
        /// The extensions of the first k-mer and the place of the extensions of the k-mer at the end being extended.
        uint8_t seed_extensions = 0;
        const uint8_t *extensions = nullptr;
        /// The k-mer at the end which is being extended, read in the direction of the extension, and its reverse
        /// complement. (In the unidirectional model, it is always the k-mer as it is in the simplitig.)
        kmer_t current = 0, complement = 0;
        kmer_t seed = 0;
        /// The k-mer which is being looked up (as it is stored), and what it would be at the end of the simplitig.
        kmer_t key = 0, next = 0, next_complement = 0;
        Lookup lookup;
        /// The nucleotides appended to the right of the first k-mer, and those prepended to it (the last one first).
        std::vector<uint8_t> right, left_nucleotides;
    };
    static constexpr uint8_t UNKNOWN = 0x80;

    KMerSet<kmer_t> &set_;
    const bool complements_, concurrent_;
    std::atomic<size_t> &next_partition_;
    /// The simplitigs are written to parts of a limited size, whose memory is reserved in advance, so that no large
    /// array has to grow (which could take twice its memory for a while) when the set of k-mers is in the memory.
    std::vector<PackedSequences> &output_;
    const uint64_t part_nucleotides_ = greedy_detail::GreedyParams().simplitig_part_nucleotides;
    const size_t part_sequences_ = greedy_detail::GreedyParams().simplitig_part_sequences;
    /// The k-mers from which the next simplitigs start are taken from these places of a partition.
    kmer_t *seed_ = nullptr, *seed_end_ = nullptr;
    bool seeds_left_ = true;
    std::vector<uint8_t> simplitig_;

    /// Start a simplitig from a k-mer which is in no simplitig; return false if there is no such k-mer.
    bool Start(Walk &walk, const Finder &find) {
        while (seeds_left_) {
            if (seed_ == seed_end_) {
                // Take another partition.
                const size_t partition = next_partition_.fetch_add(1, std::memory_order_relaxed);
                if (partition >= KMerSet<kmer_t>::PARTITIONS) {
                    seeds_left_ = false;
                    break;
                }
                seed_ = set_.partition_begin(partition);
                seed_end_ = set_.partition_end(partition);
                continue;
            }
            kmer_t *place = seed_++;
            if (!KMerSet<kmer_t>::Claim(place, concurrent_)) continue;
            walk.left = false;
            walk.seed = walk.current = KMerSet<kmer_t>::At(place);
            if (complements_) walk.complement = ReverseComplement(walk.seed, set_.k());
            walk.extensions = find.Extensions(place);
            walk.seed_extensions = *walk.extensions;
            walk.candidates = UNKNOWN;
            walk.right.clear();
            walk.left_nucleotides.clear();
            return true;
        }
        return false;
    }

    /// Write the finished simplitig.
    void Finish(Walk &walk) {
        const int k = set_.k();
        simplitig_.assign(walk.left_nucleotides.rbegin(), walk.left_nucleotides.rend());
        for (int i = 0; i < k; ++i) simplitig_.push_back(uint8_t(kmer_set_detail::Low64(AtIndex(walk.seed, k, i))));
        simplitig_.insert(simplitig_.end(), walk.right.begin(), walk.right.end());
        if (output_.empty() || output_.back().size() >= part_sequences_ || output_.back().total_length() + simplitig_.size() > part_nucleotides_) {
            // The simplitig does not fit into the current part.
            output_.emplace_back();
            output_.back().reserve(std::max<uint64_t>(part_nucleotides_, simplitig_.size()), part_sequences_);
        }
        output_.back().append_codes(simplitig_.data(), simplitig_.size());
    }
public:
    /// The simplitigs are appended to the given parts.
    SimplitigWalker(KMerSet<kmer_t> &set, bool complements, bool concurrent, std::atomic<size_t> &next_partition, std::vector<PackedSequences> &output)
            : set_(set), complements_(complements), concurrent_(concurrent), next_partition_(next_partition), output_(output) {}

    /// Compute simplitigs until there are no k-mers left.
    void Run() {
        // (The values used in the loops are kept in local variables, so that they need not be read again and again.)
        const int k = set_.k();
        const bool complements = complements_, concurrent = concurrent_;
        const kmer_t mask = (kmer_t(1) << (2 * k)) - kmer_t(1);
        const int shift = 2 * (k - 1);
        const Finder find = set_.finder();

        // The nucleotides by which the simplitig may be extended according to the given extensions of the k-mer
        // at its end.
        auto candidates_of = [&](const Walk &walk, uint8_t extensions) -> uint8_t {
            // In the unidirectional model, the simplitig is extended to the left by the nucleotides preceding its first k-mer.
            if (!complements) return walk.left ? extensions >> 4 : extensions & 15;
            // Otherwise, it is extended (or its reverse complement, when extending to the left) to the right. If its
            // last k-mer is stored as its reverse complement, the nucleotides following it are the complements of
            // those preceding the stored k-mer.
            return walk.complement < walk.current ? kmer_set_detail::REVERSED_4_BITS[extensions >> 4] : extensions & 15;
        };
        // The first part of a round: select the k-mer which is going to be looked up and find the place in the index
        // of the set for it. Return false if the simplitig is finished.
        auto select = [&](Walk &walk) {
            if (walk.candidates & UNKNOWN) walk.candidates = candidates_of(walk, *walk.extensions);
            while (walk.candidates == 0) {
                // The simplitig cannot be extended in the current direction.
                if (walk.left) {
                    Finish(walk);
                    return false;
                }
                walk.left = true;
                if (complements) {
                    walk.current = ReverseComplement(walk.seed, k);
                    walk.complement = walk.seed;
                } else {
                    walk.current = walk.seed;
                }
                walk.candidates = candidates_of(walk, walk.seed_extensions);
            }
            const unsigned c = __builtin_ctz(walk.candidates);
            walk.candidates &= walk.candidates - 1;
            walk.nucleotide = uint8_t(c);
            if (!complements && walk.left) {
                walk.next = (walk.current >> 2) | (kmer_t(c) << shift);
                walk.key = KMerSet<kmer_t>::Mix(walk.next);
            } else {
                walk.next = ((walk.current << 2) & mask) | kmer_t(c);
                if (complements) {
                    walk.next_complement = (walk.complement >> 2) | (kmer_t(3 - c) << shift);
                    walk.key = KMerSet<kmer_t>::Mix(walk.next_complement < walk.next ? walk.next_complement : walk.next);
                } else {
                    walk.key = KMerSet<kmer_t>::Mix(walk.next);
                }
            }
            find.Prepare(walk.key, walk.lookup);
            return true;
        };
        // The last part of a round: extend the simplitig by the k-mer which was looked up if it is in the set
        // and in no simplitig.
        auto resolve = [&](Walk &walk) {
            kmer_t *place = find.Find(walk.lookup, walk.key);
            if (place == nullptr || !KMerSet<kmer_t>::Claim(place, concurrent)) return;
            if (!walk.left) walk.right.push_back(walk.nucleotide);
            // In the bidirectional model, extending to the left means extending the reverse complement to the right.
            else walk.left_nucleotides.push_back(uint8_t(complements ? 3 - walk.nucleotide : walk.nucleotide));
            walk.current = walk.next;
            walk.complement = walk.next_complement;
            walk.extensions = find.Extensions(place);
            KMERCAMEL_PREFETCH(walk.extensions);
            walk.candidates = UNKNOWN;
        };

        std::vector<Walk> walks(KMERCAMEL_SIMPLITIG_WALKS);
        // The simplitigs which are being extended, and the places for new ones.
        std::vector<Walk *> active, unused, selected;
        for (Walk &walk : walks) unused.push_back(&walk);
        for (;;) {
            while (!unused.empty() && Start(*unused.back(), find)) {
                active.push_back(unused.back());
                unused.pop_back();
            }
            if (active.empty()) break;
            selected.clear();
            for (Walk *walk : active) {
                if (select(*walk)) selected.push_back(walk);
                else unused.push_back(walk);
            }
            // Find where to look in the set, and then extend the simplitigs.
            for (Walk *walk : selected) find.LoadRange(walk->lookup);
            for (Walk *walk : selected) resolve(*walk);
            active.swap(selected);
        }
    }
};

} // namespace sparse_detail

/// Compute simplitigs of the k-mers of the set by greedily joining k-mers overlapping by k-1 nucleotides.
/// In the bidirectional model, the set has to consist of canonical k-mers.
/// The simplitigs follow the extensions of the k-mers (see KMerSet) and they need not be maximal.
/// The set is used up: it is released as soon as the simplitigs are found (before they are put together,
/// so that this needs no additional memory).
template <typename kmer_t>
PackedSequences SimplitigsFromKMerSet(KMerSet<kmer_t> &&kmers, bool complements) {
    // The parts with the simplitigs found by each thread.
    std::vector<std::vector<PackedSequences>> outputs;
    {
        KMerSet<kmer_t> set = std::move(kmers);
        const size_t threads = RangeParts(set.size(), Threads(), size_t(1) << 12);
        outputs.resize(threads);
        std::atomic<size_t> next_partition{0};
        ParallelFor(threads, [&](size_t thread, int) {
            sparse_detail::SimplitigWalker<kmer_t>(set, complements, threads > 1, next_partition, outputs[thread]).Run();
        }, int(threads));
    }
    PackedSequences simplitigs;
    uint64_t nucleotides = 0;
    size_t count = 0;
    for (const std::vector<PackedSequences> &parts : outputs) {
        for (const PackedSequences &part : parts) {
            nucleotides += part.total_length();
            count += part.size();
        }
    }
    simplitigs.reserve(nucleotides, count);
    // (The memory of the appended parts is returned to the system once in a while.)
    size_t appended = 0;
    for (std::vector<PackedSequences> &parts : outputs) {
        for (PackedSequences &part : parts) {
            simplitigs.append(part);
            part = PackedSequences();
            if (++appended % 64 == 0) kmer_set_detail::ReturnReleasedMemory();
        }
    }
    outputs.clear();
    kmer_set_detail::ReturnReleasedMemory();
    return simplitigs;
}

/// Return the given k-mers as sequences.
template <typename kmer_t>
PackedSequences KMersAsSequences(const std::vector<kmer_t> &kMers, int k) {
    PackedSequences sequences;
    sequences.reserve(uint64_t(kMers.size()) * k, kMers.size());
    std::vector<uint8_t> nucleotides(k);
    for (const kmer_t &kMer : kMers) {
        for (int i = 0; i < k; ++i) nucleotides[i] = uint8_t(kmer_set_detail::Low64(AtIndex(kMer, k, i)));
        sequences.append_codes(nucleotides.data(), k);
    }
    return sequences;
}

/// Greedily find the approximate Hamiltonian path with longest overlaps in the overlap graph of the given k-mers.
/// The vertex i is the i-th k-mer and, if complements are provided, the vertex i + n is its reverse complement;
/// the result contains the successor of each vertex (or size_t(-1)) and the length of their overlap.
/// If complements are provided, treat k-mer and its complement as identical.
/// If this is the case, k-mers are expected to contain only one k-mer from a complement pair.
/// Moreover, if so, the resulting Hamiltonian path contains two superstrings which are reverse complements of one another.
/// If lower_bound is set to true, return a shortest cycle cover instead.
/// (This keeps each k-mer as a sequence of its own, which needs much more memory than GlobalSparse.)
template <typename kmer_t, typename kh_wrapper_t>
overlapPath OverlapHamiltonianPathSparse(kh_wrapper_t, std::vector<kmer_t> &kMers, int k, bool complements,
                                         bool lower_bound = false) {
    PackedSequences sequences = KMersAsSequences(kMers, k);
    return OverlapHamiltonianPath(sequences, k, complements, lower_bound).ToOverlapPath(complements);
}

/// Construct the superstring and its mask from the given overlapPath path in the overlap graph.
/// If reverse complements are considered and the overlapPath path contains two paths which are reverse complements of one another,
/// return only one of them.
template <typename kmer_t, typename kh_wrapper_t >
size_t SuperstringFromPathSparse(kh_wrapper_t wrapper, const overlapPath &hamiltonianPath, const std::vector<kmer_t> &kMers, std::ostream& of, std::ostream *maskf, const int k, const bool complements) {
    MaskStatistics min_stats, max_stats;
    size_t kMersCount = kMers.size() * (1 + complements);
    auto edgeFrom = hamiltonianPath.first;
    auto overlaps = hamiltonianPath.second;

    // Find the vertex in the overlap graph with in-degree 0.
    std::vector<bool> isStart(kMersCount, true);
    for (auto edge : edgeFrom) {
        if (edge != size_t(-1)) isStart[edge] = false;
    }
    size_t start = 0;
    for (; start < kMersCount && !isStart[start]; ++start);

    auto *kMersDict = wrapper.kh_init_set();

    if (maskf != nullptr) {
        for (auto kMer : kMers) {
            int ret;
            wrapper.kh_put_to_set(kMersDict, kMer, &ret);
        }
    }

    kmer_t last = access(kMers, start);
    of << letters[(uint64_t)BitPrefix(access(kMers, start), k, 1)];
    if (maskf != nullptr) (*maskf) << Masked(NucleotideAtIndex(last, k, 0), true);
    min_stats.Add(true);
    max_stats.Add(true);
    size_t length = k;

    // Move from the first k-mer to the last which has no successor.
    while(edgeFrom[start] != size_t(-1)) {
        int overlapLength = overlaps[start];
        kmer_t current = access(kMers, edgeFrom[start]);
        length += k - overlapLength;
        if (overlapLength != k - 1) {
            std::string unmaskedNucleotides = NumberToKMer(BitPrefix(last, k-1, k-1-overlapLength), k-1-overlapLength);
            std::transform(unmaskedNucleotides.begin(), unmaskedNucleotides.end(), unmaskedNucleotides.begin(), tolower);
            of << unmaskedNucleotides;
            min_stats.Add(false, unmaskedNucleotides.size());
        }
        // If provided, output also mask maximizing ones.
        if (maskf != nullptr) for (int j = 0; j < k - overlapLength; ++j) {
            last <<= 2;
            last |= AtIndex(current, k, overlapLength + j);
            last = BitSuffix(last, k);
            if (containsKMer(kMersDict, wrapper, last, k, complements)) {
                (*maskf) << Masked(NucleotideAtIndex(last, k, 0), true);
                max_stats.Add(true);
            } else {
                (*maskf) << Masked(NucleotideAtIndex(last, k, 0), false);
                max_stats.Add(false);
            }
        }
        last = access(kMers, edgeFrom[start]);
        of << letters[(uint64_t)BitPrefix(access(kMers, edgeFrom[start]), k, 1)];
        min_stats.Add(true);
        start = edgeFrom[start];
    }

    // Print the trailing k-1 characters.
    last = BitSuffix(last, k-1);
    std::string unmaskedNucleotides = NumberToKMer(last, k-1);
    std::transform(unmaskedNucleotides.begin(), unmaskedNucleotides.end(), unmaskedNucleotides.begin(), tolower);
    of << unmaskedNucleotides;
    if (maskf != nullptr) {
        for (int j = 1; j < k; ++j) (*maskf) << Masked(NucleotideAtIndex(last, k, j), false);
        (*maskf) << std::endl;
    }
    wrapper.kh_destroy_set(kMersDict);

    WriteSuperstringLog(length, "min-one", min_stats);
    if (maskf != nullptr) WriteSuperstringLog(length, "max-one", max_stats);
    return length;
}

/// Compute simplitigs of the given k-mers (see SimplitigsFromKMerSet). The k-mers are released.
template <typename kmer_t>
PackedSequences SimplitigsFromKMers(std::vector<kmer_t> &kMers, int k, bool complements) {
    KMerSet<kmer_t> set = KMerSetFromVector(kMers, k, complements);
    std::vector<kmer_t>().swap(kMers);
    return SimplitigsFromKMerSet(std::move(set), complements);
}

/// Get the approximated shortest superstring of the given k-mers using the global greedy algorithm.
///
/// The k-mers are first joined to simplitigs (i.e., by overlaps of length k-1) and these are then joined by
/// the algorithm for simplitigs; both parts use the number of threads given by SetThreads.
/// If complements are provided, treat k-mer and its complement as identical.
/// If this is the case, k-mers are expected not to contain both k-mer and its complement.
/// Warning: this will destroy kMers.
template <typename kmer_t, typename kh_wrapper_t>
void GlobalSparse(kh_wrapper_t wrapper, std::vector<kmer_t> &kMers, std::ostream& of, std::ostream *maskf, int k, bool complements) {
    if (kMers.empty()) {
        throw std::invalid_argument("input cannot be empty");
    }
    PackedSequences simplitigs = SimplitigsFromKMers(kMers, k, complements);
    Global(wrapper, kmer_t(0), simplitigs, of, maskf, k, complements);
}

// Undefine the access macro, so it does not interfere with other files.
#undef access
