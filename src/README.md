# KmerCamel🐫 internals 

## Parsing FASTA files and storing k-mers

To parse FASTA files, we use the `kseq.h` library. To support large sequences, we use the version from [seqtk](https://github.com/lh3/seqtk/blob/master/kseq.h).
The inputs of the greedy algorithm (and of the `bms` subcommand) are read by a parser working on large blocks of the input (`fasta_reader.h`), which follows the conventions of `kseq.h`.
We represent *k*-mers as integers, where the size of the integer is selected depending on *k* without any need to recompile.
We use 64bit integers, 128bit integers from GCC and 256bit integers implemented in `uint256_t` folder.
To achieve this while keeping high performance, we use C++ templates and, where needed, C macros.
Efficient operations on *k*-mers are implemented in the `kmer.h` file.
*k*-mers are stored in a `khash.h` hash table. We modified the original version to internally use 64bit integers to support very large *k*-mer sets and also use Wang hash instead of the default one.
We implement wrapper operations over `khash.h` in `khash_utils.h` and the *k*-mer parser in `parser.h`.

## Global greedy

The global greedy algorithm in its core works in the unidirectional model as follows:
```python
def global_greedy(K):
    while len(K) > 1:
        a, b = two_most_overlapping(K)
        K = K + {merge(a, b)} - {a, b}
    return K.first()
```

In the bidirectional model, we additionally always merge the reverse complements of `a` and `b`, while never merging two reverse complementary strings.

To achieve high performance, the problem is split into three parts.
In the first step, we realize that first k-mers with overlap *k-1* are merged in no specific order, which corresponds to computing greedy simplitigs.
In the second step, for each simplitig we compute its successor
without actually merging them, and we obtain the masked superstring in the last step.

The simplitigs are stored one after another in a single array with two bits per nucleotide (`sequences.h`).
Each simplitig has two ends and the second step determines which pairs of ends are joined and with what overlap;
in the bidirectional model, the join of two ends represents both the merge of two simplitigs and the merge of their reverse complements.
For each overlap length *d* from *k-1* down to 0, we need to find the pairs of free ends such that the prefix of length *d* at one end
equals the suffix of length *d* at the other, and join them unless this is forbidden
(an end is never joined to itself or to the other end of its path of simplitigs).
As pairs that cannot be joined never become joinable later, it is enough to go through the overlap lengths once.

Instead of hash tables, we use two sorted lists, which are only accessed sequentially:
- The list of the free ends sorted by their prefixes of length *k-1*. For every *d*, the ends with the same prefix of length *d* are consecutive in it.
- The list of the free ends sorted by their suffixes of length *d*. When split by the first nucleotide of the suffixes,
  it consists of four parts sorted by the suffixes of length *d-1*, so the list for *d-1* is obtained by merging these four parts.

The pairs are then found by a single pass through both lists for each *d*; only the ends which are actually joined are accessed at random
(with prefetching, as they wait in a short queue before they are joined).
In the bidirectional model, each pair appears twice in the lists (the prefix of the first end with the suffix of the second one and vice versa),
so the entries of joined ends are removed lazily. For *d = k-1*, where most of the unitigs get joined, this is avoided by having only the ends
with a canonical prefix in the first list and only the ends with a canonical suffix in the second list; the lists are then built again from the remaining free ends.
For *k-1 > 32*, the first list contains only the first 32 nucleotides of the prefixes and the rest is compared using the simplitigs,
and once *d <= 32*, the algorithm continues with 64-bit prefixes and suffixes.

When writing the superstring, the order of the simplitigs is first obtained by following the path from many simplitigs at once
(so that the cache misses of the individual walks overlap), and the simplitigs are then prefetched ahead of their decoding.

The global greedy is implemented in the `global.h` file. The results for random inputs are checked in the unit tests by
an independent implementation of the conditions that a result of the greedy algorithm has to satisfy (`tests/greedy_verifier.h`).
The same computation directly from *k*-mers (`global_sparse.h`) is no longer used by the command line tool,
as the algorithm above is efficient also for simplitigs consisting of single *k*-mers.

The BMS storage format (`bms` subcommand) is implemented in the `bms.h` file. It runs the global greedy on the input unitigs and, while traversing the resulting Hamiltonian path, records the unitig joins by `(k-1)`-overlaps and the order of unitigs (for abundances).
The `bms2unitigs` subcommand (`BMSToUnitigs` in `bms.h`) decodes the unitigs by reading the superstring, the mask, and the joins in blocks at the same time,
keeping only the `k-1` characters of the superstring behind the current block; the ends of the unitigs are found by comparing eight characters of the mask and the joins at once.
The archives can be checked by `tests/bms_verify.cpp` (built by `make bms_verify`), which decodes the unitigs from an archive, compares them with the input,
and checks that their order and overlaps can be produced by the greedy algorithm.

## Local greedy

The local greedy in its core works as follows:
```python
def local_greedy(K):
    result = ""
    while len(K) > 0:
        current = K.first()
        K = K - {current}
        while largest_overlap(K, current) >= k - d_max:
            a = most_overlapping(K, current)
            current = merge(a, current)
            K = K - {a}
        result = result + current
    return result
```

The *k*-mers with largest overlap are found simply by iterating over all possible extensions of length up to `d_max`.

The local greedy is implemented in the `local.h` file.

## Mask optimization

We implement three different mask optimization algorithms:
- Minimizing the number of 1s in the mask.
- Maximizing the number of 1s in the mask.
- Minimizing the number of runs of 1s in the mask.

Minimization/maximization of 1s is implemented by a simple two pass algorithm, where in the first pass *k*-mers
are loaded and in the second, the mask is masked at all positions or at the first position respectively.

Minimization of runs of 1s is done in three steps. First, the intervals of consecutive *k*-mers which can be masked to 1 are obtained.
Second, we set intervals with *k*-mers not appearing elsewhere to 1 and after all intervals with resolved *k*-mers to 0.
This step is important as it significantly reduces the problem size.
Finally, e pass the rest to a GLPK ILP solver to minimize the number of 1s in the mask.

The mask optimization is implemented in the `masks.h` file.

## Aho-Corasick-based versions and other experimental algorithms

All the experimental algorithms are in the folder `ac`.