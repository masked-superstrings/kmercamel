# KmerCamel🐫
[![BioConda Install](https://img.shields.io/conda/dn/bioconda/kmercamel.svg?style=flag&label=BioConda%20Install)](https://anaconda.org/bioconda/kmercamel)
[![KmerCamel test](https://github.com/masked-superstrings/kmercamel/actions/workflows/ci.yml/badge.svg)](https://github.com/masked-superstrings/kmercamel/actions/)

<!-- vim-markdown-toc GFM -->

* [Introduction](#introduction)
* [Prerequisites](#prerequisites)
* [Getting started](#getting-started)
  * [Installation](#installation)
  * [Compression for k-mer set storage](#compression-for-k-mer-set-storage)
  * [BMS archives of unitigs](#bms-archives-of-unitigs)
  * [k-mer set indexing](#k-mer-set-indexing)
  * [Multithreading](#multithreading)
  * [Memory-efficient variant](#memory-efficient-variant)
  * [Time and memory](#time-and-memory)
* [Detailed instructions](#detailed-instructions)
* [How it works](#how-it-works)
* [How to test](#how-to-test)
* [Issues](#issues)
* [Changelog](#changelog)
* [Licence](#licence)
* [Contact](#contact)

<!-- vim-markdown-toc -->

## Introduction

KmerCamel🐫 is a tool for efficiently representing a set of k-mers by a [masked superstring](https://doi.org/10.1101/2023.02.01.526717).

It is based on the following paper:

> Ondřej Sladký, Pavel Veselý, and Karel Břinda: Masked superstrings as a unified framework for textual *k*-mer set representations. *bioRxiv* 2023.02.01.526717, 2023.
[https://doi.org/10.1101/2023.02.01.526717](https://doi.org/10.1101/2023.02.01.526717)

See [supplementary materials](https://github.com/masked-superstrings/ms-supplement) of the aforementioned paper for experimental results with KmerCamel🐫.

The computation of masked superstring using KmerCamel🐫 is done in two steps -
first a superstring is computed with its default mask and then its mask can be optimized.

KmerCamel🐫 implements in the `compute` subcommand the BIGREEDY algorithm for masked superstring computation that operates in two different regimes:
- Either, it reads an input FASTA file (optionally `gzip`ed), retrieves the associated $k$-mers, and computes masked superstrings by first internally computing simplitigs and then merging these on the largest overlap.
- Or, providing the `-S` param, it inputs a FASTA file with repetition-free SPSS, such as unitigs or simplitigs (optionally `gzip`ed), with each unitig/simplitig on a separate line. The algorithm then skips the initial compute-heavy part of computing simplitigs and proceeds by merging the provided unitigs/simplitigs.

KmerCamel🐫 supports all $k < 128$ and in the first regime, it enables $k$-mer filtering by minimum threshold frequency (`-z` param).
In both regimes, KmerCamel🐫 outputs a fasta file with a single record - a masked-cased superstring, which is in the nucleotide alphabet with case of the letters determining the mask symbols. The default masks are min-ones (minimize the number of ones) and max-one masks can be computed with the `-M` param, or the `maskopt` subcommand.



## Prerequisites

* GCC
* Zlib
* GLPK (can be installed via `apt-get install libglpk-dev` on Ubuntu or `brew install glpk` on macOS)

## Getting started

### Installation

Download and compile KmerCamel🐫 by running the following commands:

```
git clone --recursive https://github.com/masked-superstrings/kmercamel
cd kmercamel && make
```

Alternatively, you can install KmerCamel from [bioconda](https://bioconda.github.io/):
```
   conda install bioconda::kmercamel
```

### Compression for k-mer set storage

```
kmercamel compute -k 31 -o ms.msfa yourfile.fa         # Compute MS with the default mask
kmercamel ms2mssep -m mask.m -s superstring.s ms.msfa  # Extract superstring and mask
bzip2 --best mask.m
xz -T1 -9 superstring.s
```

For a super-efficient compression of the superstring (often <2 bits / bp), you use some of the specialized tools based on statistical compression such as [GeCo3](https://github.com/cobilab/geco3) or [Jarvis3](https://github.com/cobilab/jarvis3).

If the masked superstrings are to be computed from simplitigs/unitigs, change the first line to `kmercamel compute -k 31 -o ms.msfa -S simplitigs.fa`.

### BMS archives of unitigs

The BMS (BiGreedy Masked Superstring) storage format losslessly stores unitigs, up to their order and orientation, together with their abundances.
```
kmercamel bms -k 31 -A unitigs.fa          # Creates unitigs.superstr, unitigs.mask, unitigs.joins, and unitigs.abundances
xz -T1 -9 unitigs.superstr
bzip2 --best unitigs.mask unitigs.joins unitigs.abundances
```
The input is assumed to consist of unitigs, but this is not checked. The four output files are:
- `.superstr`: the BiGreedy superstring S as a single line over `ACGT` (the same superstring as `compute -S`),
- `.mask`: the default min-one mask M of S as a single line of `0`/`1` characters,
- `.joins`: a single line J of `0`/`1` characters of the same length; `J[i] = 1` iff a unitig starts at position `i` and is merged with the previous unitig by a `(k-1)`-overlap,
- `.abundances` (only with `-A`): the abundance of each unitig multiplied by 10 and rounded, one per line, in the order in which the unitigs appear in S. The abundance is read from the `ka:f:` header tag (Logan) or, if absent, the `km:f:` tag (BCALM).

The output files are named after the input with `.gz` and `.fa`/`.fasta`/`.fna` removed; use `-o PREFIX` to choose another prefix.
The input may be gzipped or read from the standard input (`-`); e.g., for unitigs compressed by zstd, use `zstd -dc unitigs.fa.zst | kmercamel bms -k 31 -o unitigs -`.

To decode the unitigs, split S into the maximal runs of ones in M, extend each run by the next `k-1` characters of S, and split these simplitigs at the ones in J (each piece again extended by `k-1` characters).
The unitigs may be reordered and reverse complemented (use `-u` to preserve orientation).
The `bms2unitigs` subcommand does this in a single pass over the archive:
```
kmercamel bms2unitigs -k 31 -A bms     # Creates bms.unitigs.fa from bms.{superstr,mask,joins,abundances}
```
The unitigs are output in the order and orientation in which they appear in S, numbered from 0 in the headers (`>0`, `>1`, ...).
With `-A`, the headers also contain the abundances divided by 10 in the `ka:f:` tag (e.g., `>0 ka:f:3.6`).
Use `-o FILE` to choose another output file.
The archive is not checked to be valid (e.g., that M is the min-one mask), only that S, M, and J have the same length and that there are as many abundances as unitigs.

### k-mer set indexing

Example with [FMSI](https://github.com/masked-superstrings/fmsi):
```
kmercamel compute -k 31 -o /dev/null -M mas-opt.msfa yourfile.fa   # Compute MS and the max-one mask
fmsi index -p ms-opt.msfa                                          # Create a k-mer index
```

### Multithreading

The subcommands `compute` (with the default BIGREEDY algorithm), `lowerbound`, and `bms` use the number of threads given by `-t` (one by default), and `maskopt` (for max-one and min-one masks) the number given by `-T`:
```
kmercamel compute -k 31 -t 8 -o ms.msfa yourfile.fa                  # Compute MS using 8 threads
kmercamel bms -k 31 -t 8 unitigs.fa                                  # BMS archive using 8 threads
kmercamel maskopt -t max-one -T 8 -o ms-opt.msfa -k 31 ms.msfa       # Mask optimization using 8 threads (-t is the mask type here)
```
All steps run in parallel: reading the input, collecting the $k$-mers, computing simplitigs, merging them greedily, and writing the output.

- With more than one thread, the threads choose among equally long overlaps in the order in which they get to them, so **the superstring may differ between runs** (in the order and orientation of its parts and slightly in its length). It is always a result of the BIGREEDY algorithm for some tie-breaking and it represents exactly the same $k$-mers. With one thread, the output is always the same. The results of `lowerbound` and `maskopt` do not depend on the number of threads.
- A gzipped input is decompressed by a single thread (about 3 seconds per GB of the decompressed input), which limits the speedup for inputs which are otherwise processed quickly, such as unitigs. Uncompressed inputs are read several times faster, also from the standard input: e.g., `zstd -dc unitigs.fa.zst | kmercamel bms -k 31 -t 8 -o unitigs -`.

### Memory-efficient variant

For very large sets of unitigs or simplitigs, `bms` and `compute -S` have a variant of the BIGREEDY algorithm which needs several times less memory. It is selected by the option `-E` (or `--memory-efficient`):
```
kmercamel bms -k 31 -A -E unitigs.fa                                 # BMS archive using little memory
kmercamel compute -k 31 -o ms.msfa -S -E simplitigs.fa               # MS using little memory
```

- It needs two bits per nucleotide of the input plus about 11-14 bytes per unitig/simplitig (including the abundances for `bms -A`), instead of the 40-70 bytes given [below](#time-and-memory) for the default variant. For example, for $k = 31$ and unitigs with only 3.7 $k$-mers on average, this is about 43-47 bits per $k$-mer (depending on the number of the unitigs).
- It uses a single thread, so it cannot be combined with `-t`, and it takes about 1.5-2 times longer than the default variant with one thread. E.g., for 37.9M unitigs with 2.8G nucleotides ($k = 31$), `bms -A` takes 30 seconds and 1.2 GB of memory with `-E`, and 20 seconds and 3.2 GB without it (on a laptop with Apple M4).
- The superstring is a result of the BIGREEDY algorithm as well, but ties among equally long overlaps are broken in a different way, so it differs from the superstring of the default variant (also slightly in its length). It is always the same for the same input.
- For `compute`, the input has to be simplitigs or unitigs (`-S`), and the mask maximizing ones (`-M`) is not available; use `maskopt` afterwards, which needs more memory, however.

### Time and memory

The following measurements are from a desktop computer with a 6-core CPU (AMD Ryzen 5 3600, 12 hardware threads) for $k = 31$ and gzipped inputs.

Computing a masked superstring from scratch for the 368M $k$-mers of a human microbiome sample takes about 55 seconds with one thread and 13 seconds with 12 threads, and it needs 3.6 GB of memory.
In general, the memory is about 10-12 bytes per distinct $k$-mer for $k \le 31$ (the $k$-mers themselves take 8 bytes; for $k \le 63$ and $k \le 127$ they take 16 and 32 bytes, respectively), however many times the $k$-mers occur in the input;
if the $k$-mers form very many simplitigs, the requirements of merging simplitigs given below may be higher.
(The human genome has not been measured with the current version; the previous one needed about 30 minutes and 36 GB.)

It is faster to compute masked superstrings (or BMS archives) from unitigs/simplitigs (`-S`), as the time is then proportional to the number of unitigs/simplitigs and their cumulative length
instead of the number of $k$-mers. For instance, for 13.8M unitigs of the same sample with 781M nucleotides in total, `kmercamel bms` takes about 11 seconds with one thread and 5 seconds with 12 threads
(including about 3 seconds of decompressing the gzipped input; from an uncompressed file, it takes 2.6 seconds with 12 threads) and uses 0.8 GB of memory.
For $k \le 33$, the memory consumption in this regime is two bits per nucleotide plus about 40-70 bytes per unitig/simplitig.

## Detailed instructions

Examples of computing masked superstrings (`compute` subcommand):
```
kmercamel compute -k 31 -o ms.msfa yourfile[.fa|.fa.gz]              # From a (gziped) fasta file, use "-" for stdin
kmercamel compute -k 31 -o ms.msfa -S simplitigs.fa                  # Faster computation from simplitigs/unitigs.
kmercamel compute -k 31 -o ms.msfa -z 2 yourfile.fa                  # Represent only k-mers appearing at least z=2 times
kmercamel compute -k 31 -o ms.msfa -u yourfile.fa                    # Treat k-mer and its reverse complement as distinct
kmercamel compute -k 31 -o ms.msfa -M ms-max-one.msfa yourfile.fa    # Also store MS with maximum ones
kmercamel compute -k 31 -o ms.msfa -t 8 yourfile.fa                  # Use 8 threads (see Multithreading above)
kmercamel compute -k 31 -o ms.msfa -S -E simplitigs.fa               # Use little memory (see Memory-efficient variant above)
```
If the input file are simplitigs (or eulertigs), the execution can be significantly speeded up by adding the `-S` flag.
However, note that if `-S` is used with matchtigs (SPSS with repetitions), it may result it unnecessarily long outputs. The output will still be correct, but the default masks are not guaranteed to be min-one.

Examples of optimizing masks:
```
kmercamel maskopt -t max-one -o ms-opt.msfa -k 31 ms.msfa         # Maximize the number of 1s in the mask
kmercamel maskopt -t min-one -o ms-opt.msfa -k 31 ms.msfa         # Minimize the number of 1s in the mask
kmercamel maskopt -t max-one -T 8 -o ms-opt.msfa -k 31 ms.msfa    # The same using 8 threads
```

Format conversions:
```
kmercamel mssep2ms -m dataset.m -s dataset.s -o dataset.msfa  # M and S -> mask-cased MS in msfa
kmercamel ms2mssep -m dataset.m -s dataset.s dataset.msfa     # Mask-cased MS -> M and S
kmercamel spss2ms -k 31 -o dataset.msfa dataset.rspss         # rSPSS/general fasta to its corresponding MS
kmercamel ms2spss -k 31 -o dataset.rspss dataset.msfa         # Splitting MS in msfa into rSPSS in fa
```

Compute lower bound on the minimum possible superstring length of a k-mer set:
```
./kmercamel lowerbound -k 31 yourfile.fa        # Print the lower bound.
./kmercamel lowerbound -k 31 -S simplitigs.fa   # Computation of lower bound faster directly from maximal simplitigs.
./kmercamel lowerbound -k 31 -z 2 yourfile.fa   # Filter k-mer with fewer occurrences than 2
./kmercamel lowerbound -k 31 -t 8 yourfile.fa   # Use 8 threads
```

Compute the BMS archive from unitigs (see [above](#bms-archives-of-unitigs)):
```
kmercamel bms -k 31 unitigs.fa                # Superstring, mask, and unitig joins
kmercamel bms -k 31 -A -o out unitigs.fa.gz   # Also abundances; output to out.superstr, out.mask, out.joins, out.abundances
kmercamel bms -k 31 -t 8 unitigs.fa           # Use 8 threads
kmercamel bms -k 31 -E unitigs.fa             # Use little memory (and a single thread)
kmercamel bms2unitigs -k 31 -A out            # Decode the unitigs with abundances from the archive to out.unitigs.fa
```

To view all options for a particular subcommand, run `kmercamel <subcommand> -h`.


## Advanced and experimental usage

KmerCamel🐫 supports two other algorithms for MS computation, _local greedy_ and _streaming_.

```
kmercamel compute -k 31 -o ms.msfa -a [streaming|local-greedy] yourfile.fa  # Use a different algorithm instead of BIGREEDY (`greedy`)
```

Additionally, KmerCamel🐫 experimentally implements BIGREEDY and local greedy algorithms in their Aho-Corasick automaton versions (`greedy-ac`, `local-greedy-ac`).
Note that they are much slower than the original versions, but they can handle arbitrarily large $k$s.


KmerCamel🐫 also supports the option to minimize the number of runs of ones in the mask.

```
kmercamel maskopt -t min-run -o ms-opt.msfa -k 31 ms.msfa         # Optimal potentially slow algorithm for minimizing the number of runs of consecutive 1s in the mask
kmercamel maskopt -t approx-min-run -o ms-opt.msfa -k 31 ms.msfa  # Inexact fast heuristic for minimizing the number of runs of consecutive 1s in the mask
```

## How it works

For details about the algorithms and their implementation, see the [Code README](./src/README.md).

## How to test

To ensure correctness of the results, KmerCamel🐫 has two levels of tests - unit tests and file-specific integration tests.

For integration tests  install [jellyfish (v2)](https://github.com/gmarcais/Jellyfish)
and add it to PATH.

You can verify all the algorithms for `1 < k < 128` on a *S. pneumoniae* by running `make verify`.
To run it on another dataset, see the [verification script](./verify.py).

You can run the C++ unittests by `make cpptest`.

The computation of masked superstrings from $k$-mers by the BIGREEDY algorithm is tested by `make kmertest`: for several $k$, in both the bidirectional and the unidirectional model, with the frequency filter, and with one and several threads,
the result is checked by `ms_verify`. This checker (`tests/ms_verify.cpp`, built by `make ms_verify`) shares no code with the algorithm: it verifies that the masked superstring represents exactly the $k$-mers of the input, each once,
and that it can be produced by the greedy algorithm (which matters especially with more threads, where the result is not unique). Run it as `./ms_verify -k 31 input.fa ms.msfa` (with `-u` and `-z` as for `compute`);
it keeps the $k$-mers as strings, so it is meant for inputs with up to a few million $k$-mers.

The `bms` and `bms2unitigs` subcommands are tested by `make bmstest`, which runs `python3 tests/bms_test.py`, checks BMS archives of simplitigs for several $k$ by `bms_verify`, and checks that `bms2unitigs` decodes the input simplitigs from them.
This checker (`tests/bms_verify.cpp`, built by `make bms_verify`) decodes the unitigs from an archive, compares them with the input, and verifies that the superstring
can be produced by the greedy algorithm; run it as `./bms_verify -k 31 unitigs.fa PREFIX` (with `-u` for archives computed with `-u`).
The same checks are done for the memory-efficient variant (`-E`) of `bms` and `compute`.

To run all the test, simply run `make test`.

## Issues

Please use [Github issues](https://github.com/masked-superstrings/kmercamel/issues).


## Changelog

See [Releases](https://github.com/masked-superstrings/kmercamel/releases).


## Licence

[MIT](https://github.com/masked-superstrings/kmercamel/blob/master/LICENSE.txt)


## Contact

[Ondrej Sladky](https://iuuk.mff.cuni.cz/~sladky/) \<ondra.sladky@gmail.com\>

