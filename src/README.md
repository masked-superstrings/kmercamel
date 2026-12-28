# KmerCamel🐫 internals 

## Parsing FASTA files and storing k-mers

To parse FASTA files, we use the `kseq.h` library. To support large sequences, we use the version from [seqtk](https://github.com/lh3/seqtk/blob/master/kseq.h).
The inputs of the greedy algorithm (and of the `bms` subcommand) are read by a parser working on large blocks of the input (`fasta_reader.h`), which follows the conventions of `kseq.h`.
We represent *k*-mers as integers, where the size of the integer is selected depending on *k* without any need to recompile.
We use 64bit integers, 128bit integers from GCC and 256bit integers implemented in `uint256_t` folder.
To achieve this while keeping high performance, we use C++ templates and, where needed, C macros.
Efficient operations on *k*-mers are implemented in the `kmer.h` file.

For the global greedy algorithm, the set of *k*-mers is kept in sorted arrays (`kmer_set.h`), which are built without hashing so that all threads can take part:
- Each (canonical) *k*-mer is first *mixed* by a fixed bijection which makes it look like a random number, so the stored values are spread uniformly whatever the input is, and the set is split into 4096 partitions by their highest bits.
- While the input is read, each thread collects the *k*-mers for each partition in a small buffer and passes full buffers to the partition. A partition consists of a sorted array of distinct *k*-mers and of the *k*-mers added recently; when there are too many of the latter, they are sorted and merged into the former in place. The memory is thus proportional to the number of distinct *k*-mers even if they occur many times (the numbers of occurrences are kept only for the frequency filter `-z`).
- At the end, the two parts of each partition are merged directly into a single array for the whole set (so the *k*-mers are never in the memory twice), which gets an index by the next bits of the mixed *k*-mers with three to six *k*-mers per entry on average; looking up a *k*-mer means reading one entry of the index and then comparing the few *k*-mers it points to without unpredictable branches.
- Each *k*-mer comes with eight bits (its *extensions*) telling which nucleotides were seen right after it and right before it in the input.
- The arrays of the partitions are many and they grow and disappear, which `malloc` does not handle well (it keeps the released memory for arrays of the same sizes, which are not coming). Larger arrays are therefore mapped directly from the system, which takes them back as soon as they are released, and the memory released by the smaller ones is returned to the system explicitly at a few points (`malloc_trim` with glibc).

The same set is used for the masks with the minimum and maximum number of ones (see below). The other algorithms (local greedy, minimizing the number of runs of ones in a mask, streaming) store *k*-mers in a `khash.h` hash table. We modified the original version to internally use 64bit integers to support very large *k*-mer sets and also use Wang hash instead of the default one.
We implement wrapper operations over `khash.h` in `khash_utils.h` and the *k*-mer parser in `parser.h`.

## Multithreading

The number of threads is given by the `-t` option of `compute`, `lowerbound` and `bms` and by the `-T` option of `maskopt`. The parallelization (`threads.h`) follows the design of `kthread.c` from [minimap2](https://github.com/lh3/minimap2):
- `ParallelFor` runs the iterations of a loop on several threads (as `kt_for`).
- `OrderedPipeline` processes a stream of items in steps (as `kt_pipeline`): the items are produced one at a time, transformed by several threads at once, and then consumed in the order in which they were produced. It is used for reading (one thread at a time reads and decompresses a chunk of the file consisting of whole records, the other threads parse the chunks, and the results are put together in the order of the file) and for writing (the output for consecutive parts of the superstring is prepared by the threads and written in order; when there are more output files, as for `bms`, they are written at the same time).

A gzipped input is decompressed by a single thread, which then limits the speed of reading; uncompressed inputs (also from the standard input, e.g., from `zstd -dc`) are read several times faster.

With one thread, all computations are deterministic. With more threads, the greedy algorithm makes its choices among equally good joins in the order in which the threads get to them, so the resulting superstring may differ between runs (in the order and orientation of its parts and slightly in its length); it is always a superstring which the greedy algorithm can produce with some tie-breaking (see below). The lower bound does not depend on the number of threads.

## Global greedy

The global greedy algorithm (called BiGreedy in the bidirectional model) in its core works in the unidirectional model as follows:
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

### Simplitigs from k-mers

The simplitigs are computed from the sorted set of *k*-mers (`global_sparse.h`). A simplitig starts with a *k*-mer which is in no simplitig yet
and is extended by one *k*-mer at a time, first to the right and then to the left; each *k*-mer is claimed (by a flag stored in an unused bit of the *k*-mer)
by the simplitig which gets to it first, also among different threads, so no *k*-mer is used twice and no cycle is closed.
A simplitig is extended only by the nucleotides given by the extensions of its last *k*-mer, i.e., to the *k*-mers which were next to it somewhere in the input,
so mostly a single *k*-mer is looked up per step. To hide the latency of the memory, each thread extends several simplitigs at once:
in each round, it first finds where to look in the index for all of them, then where to look in the set, and only then examines the *k*-mers.
The simplitigs obtained this way need not be maximal (two *k*-mers overlapping by *k-1* need not be next to each other in the input,
and a simplitig may end at a *k*-mer claimed by another simplitig); the second step therefore starts with the overlap *k-1* in any case,
exactly as when unitigs or other non-maximal simplitigs are given on the input (`-S`).
Each thread writes its simplitigs to parts of a limited size, and the set of *k*-mers is released before the parts are put together, so no large array has to grow while the set is in the memory.
For a set of *k*-mers given without the sequences they come from (`GlobalSparse`), the extensions are found by looking up the possible neighbors of each *k*-mer.

### Joining simplitigs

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

With more threads, the lists are created by all threads (each goes through a part of the simplitigs, and the entries are sorted in 256 groups given by their first bits),
and for each *d* both lists are split by the values of the prefixes and suffixes into parts which are processed at the same time.
The parts have their own entries of the lists, but they share the ends: an end is in one part by its prefix and in another by its suffix,
and a join changes also the records of the other ends of the two joined paths. Each join therefore first locks the two ends and the other ends of their paths
(a locked end is marked directly in the array of the ends, so no other memory is accessed); the ends are locked in the order of their numbers, so the threads cannot block each other,
and a join is made only if the locked ends still form the two paths as when they were read.
The result corresponds to processing the joins of each overlap length in the order in which the threads made them:
each join is allowed at the moment when it is made, and an end which remains free was compared with all ends with the matching prefix or suffix,
each of which was found already joined or to be the other end of the same path, which cannot change as long as both ends are free.

### Writing the superstring

When writing the superstring, the order of the simplitigs is first obtained by following the path from many simplitigs at once
(so that the cache misses of the individual walks overlap; with more threads, each of them follows the path from its own simplitigs and they share the marks of the visited simplitigs),
and the simplitigs are then prefetched ahead of their decoding. With more threads, the path is cut into batches which are decoded at the same time and written in order.
For the mask maximizing the number of ones (`-M`), the *k*-mers at the boundaries of the simplitigs are looked up in the sorted set of the *k*-mers of the simplitigs.

### Memory-efficient variant

The option `-E` selects a variant of the global greedy for simplitigs which uses as little memory as possible and a single thread (`global_compact.h`).
Besides a working space, it keeps only the following data (`compact_sequences.h`) for *n* simplitigs:
- The nucleotides, two bits each. They are in blocks of a fixed size, so the collection grows without being copied.
- The lengths of the simplitigs (minus *k*) and, if needed, the abundances, as prefix sums in the Elias-Fano representation, which takes about *2 + log2(1 + average)* bits per number.
  The numbers are split into segments of 4096, so that each segment has a suitable number of low bits and can be created while reading the input.
- For each of the *2n* ends, a *link* with the lowest possible number of bits, *log2(2n)* rounded up: for a free end, it is the other end of its path of simplitigs, for a joined end, the end joined to it.
- For each end, one bit telling whether it is free and one bit telling whether it is a candidate for being joined with the current overlap.

The overlaps are not stored, as joined ends always have the longest possible overlap (at most *k-1*), so it is found again when writing the superstring:
if two ends joined with overlap *d* overlapped also by *d' > d* nucleotides, they were both free when processing *d'* and as they were not joined, they were the two ends of the same path;
this does not change as long as both are free, so they could not be joined with overlap *d* either.

The algorithm goes over the overlap lengths *d* from *k-1* down to 0 as the default variant. Instead of having sorted lists of prefixes and suffixes, it goes for each *d* several times through all simplitigs in their order,
and it computes for each free end its *canonical string* of length *d* and whether the simplitig (or its reverse complement) starts or ends with it at this end;
two ends may be joined if they have the same canonical string and one of them is starting and the other one ending.
1. If there are more free ends than what fits into the working space, most of the ends which overlap with no other one are filtered out, similarly as by a Bloom filter:
   the first pass marks in a table of two bits for each hash value whether there is a starting and an ending end with this value, and the second pass keeps only the ends for whose value both are marked.
   This is repeated (with another hash function) as long as it helps.
2. The remaining ends are collected in the working space with the hashes of their canonical strings and sorted by them, and the ends in each group with the same string are joined.
   If there are too many ends for the working space (which is usually the case only for *d = k-1*), this is done separately for several ranges of the hashes; if some range turns out to have too many ends, it is made smaller on the fly.
   For *d <= 30* (or slightly less with more than 2^33 simplitigs), the hash is a permutation of all strings of length *d*, otherwise the strings with the same hash are compared.
3. If the ends with a single hash do not fit into the working space (which happens for low *d* or for highly repetitive strings), they are joined while going through the simplitigs by two cursors, one for the starting and one for the ending ends, without storing the ends.

The working space takes two bytes per simplitig (at least 16 MB); a larger one would only make the computation slightly faster by decreasing the number of the ranges.
The superstring is written while following the path of simplitigs, which are prefetched several steps ahead.

### Implementation and tests

The global greedy is implemented in the `global.h` file. The results for random inputs are checked in the unit tests by
an independent implementation of the conditions that a result of the greedy algorithm has to satisfy (`tests/greedy_verifier.h`), also for several threads;
`tests/ms_verify.cpp` (built by `make ms_verify`) applies the same check to a masked superstring computed from a FASTA file, where the *k*-mers themselves are the joined strings.
The lower bound (`lower_bound.h`) is the length of the cycle cover computed by the same code without the restrictions on the joins (each end is just joined once);
any choice among equally long overlaps gives a cycle cover of the same, optimal length.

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
The represented *k*-mers are kept in the sorted set described above, which is built by several threads (`-T`).
In the second pass, the threads look up the *k*-mers of consecutive batches of the superstring at the same time and the batches are then finished
and written in the order of the superstring; when minimizing, a *k*-mer is flagged in the set when the batch with its first occurrence is finished,
so the first occurrence is the one which stays masked and the result does not depend on the number of threads.

Minimization of runs of 1s is done in three steps. First, the intervals of consecutive *k*-mers which can be masked to 1 are obtained.
Second, we set intervals with *k*-mers not appearing elsewhere to 1 and after all intervals with resolved *k*-mers to 0.
This step is important as it significantly reduces the problem size.
Finally, e pass the rest to a GLPK ILP solver to minimize the number of 1s in the mask.

The mask optimization is implemented in the `masks.h` file.

## Aho-Corasick-based versions and other experimental algorithms

All the experimental algorithms are in the folder `ac`.