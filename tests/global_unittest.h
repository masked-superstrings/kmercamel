#pragma once
#include "../src/global.h"

#include <algorithm>
#include <random>
#include <set>

#include "kmer_types.h"
#include "greedy_verifier.h"

#include "gtest/gtest.h"
typedef unsigned char byte;
namespace {
    /// The largest k supported by the k-mer type.
    constexpr int TEST_MAX_K = 4 * sizeof(kmer_t) - 1;

    std::string GlobalTestReverseComplement(const std::string &s) { return greedy_verifier::StringKeys::ReverseComplement(s); }

    /// Return the joins of n simplitigs for the path going through the given vertices of the overlap graph
    /// with the given overlaps between the consecutive ones.
    SimplitigJoins JoinsFromPath(size_t n, const std::vector<size_t> &vertices, const std::vector<int> &overlaps) {
        RawVector<uint32_t> partners(2 * n);
        RawVector<uint8_t> join_overlaps(2 * n);
        for (size_t end = 0; end < 2 * n; ++end) join_overlaps[end] = SimplitigJoins::FREE;
        for (size_t i = 0; i + 1 < vertices.size(); ++i) {
            // The vertex is left through the end opposite to the one of its number.
            size_t exit = (vertices[i] + n) % (2 * n), entry = vertices[i + 1];
            partners[exit] = entry;
            partners[entry] = exit;
            join_overlaps[exit] = join_overlaps[entry] = overlaps[i];
        }
        return SimplitigJoins(n, std::move(partners), std::move(join_overlaps));
    }

    /// Check the joins by the independent verifier; return a description of a problem or an empty string.
    std::string VerifyJoins(const std::vector<std::string> &simplitigs, int k, bool complements, bool lower_bound, const SimplitigJoins &joins) {
        std::vector<size_t> partner(2 * simplitigs.size(), greedy_verifier::NO_PARTNER);
        std::vector<int> overlap(2 * simplitigs.size(), -1);
        for (size_t end = 0; end < 2 * simplitigs.size(); ++end) {
            if (joins.is_free(end)) continue;
            partner[end] = joins.partner(end);
            overlap[end] = joins.overlap(end);
        }
        std::string problem = greedy_verifier::VerifyStrings<greedy_verifier::StringKeys>(simplitigs, k, complements, lower_bound, partner, overlap);
        if (problem.empty() && k <= 33) {
            problem = greedy_verifier::VerifyStrings<greedy_verifier::IntegerKeys>(simplitigs, k, complements, lower_bound, partner, overlap);
        }
        return problem;
    }

    std::string RandomSequence(std::mt19937_64 &random, size_t length, const std::string &alphabet = "ACGT") {
        std::string sequence(length, 'A');
        for (char &c : sequence) c = alphabet[random() % alphabet.size()];
        return sequence;
    }

    /// Generate sequences of length at least k with many overlaps of various lengths.
    std::vector<std::string> RandomSimplitigs(std::mt19937_64 &random, int k, size_t n, int kind) {
        std::vector<std::string> sequences;
        if (kind == 0) {
            // Random sequences.
            for (size_t i = 0; i < n; ++i) sequences.push_back(RandomSequence(random, k + random() % (k + 5)));
        } else if (kind == 1) {
            // Parts of a few similar genomes, often overlapping by k-1 as unitigs.
            std::vector<std::string> genomes{RandomSequence(random, 3 * k + random() % (40 * k + 10))};
            for (int g = 0; g < 3; ++g) {
                std::string copy = genomes[0];
                for (char &c : copy) if (random() % (k + 3) == 0) c = "ACGT"[random() % 4];
                genomes.push_back(copy);
            }
            while (sequences.size() < n) {
                const std::string &genome = genomes[random() % genomes.size()];
                for (size_t position = 0; position + k <= genome.size() && sequences.size() < n;) {
                    size_t length = std::min<size_t>(k + random() % (2 * k + 3), genome.size() - position);
                    std::string part = genome.substr(position, length);
                    sequences.push_back(random() % 2 ? GlobalTestReverseComplement(part) : part);
                    int type = random() % 6;
                    size_t overlap = type < 3 ? k - 1 : type < 5 ? random() % k : 0;
                    position += std::max<size_t>(length - std::min(overlap, length - 1), 1);
                }
            }
        } else if (kind == 2) {
            // Low complexity: many sequences equal to their reverse complements and many equal prefixes.
            std::string alphabet = std::vector<std::string>{"AT", "CG", "AC", "AAAT", "ACGT"}[random() % 5];
            for (size_t i = 0; i < n; ++i) sequences.push_back(RandomSequence(random, k + random() % 4, alphabet));
        } else if (kind == 3) {
            // Periodic sequences and duplicates.
            for (size_t i = 0; i < n; ++i) {
                std::string unit = RandomSequence(random, 1 + random() % 4), sequence;
                while (sequence.size() < (size_t)k + random() % 5) sequence += unit;
                if (random() % 3 == 0 && !sequences.empty()) sequence = sequences[random() % sequences.size()];
                sequences.push_back(random() % 4 == 0 ? GlobalTestReverseComplement(sequence) : sequence);
            }
        } else {
            // The k-mers of a sequence in a random order and orientation.
            std::string genome = RandomSequence(random, k + n);
            for (size_t i = 0; i + k <= genome.size() && sequences.size() < n; ++i) {
                sequences.push_back(random() % 2 ? genome.substr(i, k) : GlobalTestReverseComplement(genome.substr(i, k)));
            }
            std::shuffle(sequences.begin(), sequences.end(), random);
        }
        return sequences;
    }

    TEST(Global, SuperstringFromPath) {
        struct TestCase {
            // The vertices of the path in the overlap graph and the overlaps of the consecutive ones.
            std::vector<size_t> vertices;
            std::vector<int> overlaps;
            std::vector<std::string> kMers;
            int k;
            std::string wantResult;
            bool complements;
        };
        std::vector<TestCase> tests = {
                {
                        {1, 0, 2}, {2, 1},
                        {"ACG", "TAC", "GGC"},
                        3,
                        "TAcGgc",
                        false,
                },
                {
                        {0, 4, 5}, {1, 2},
                        {"GCC", "ACG", "TAC"},
                        3,
                        "GcCGta",
                        true,
                },
                {
                        {0, 3}, {1},
                        {"GCC", "TACG"},
                        3,
                        "GcCGta",
                        true,
                },
        };

        for (auto t : tests) {
            std::stringstream of;
            PackedSequences simplitigs = simplitigs_from_strings(t.kMers);
            SimplitigJoins joins = JoinsFromPath(t.kMers.size(), t.vertices, t.overlaps);

            size_t gotLength = SuperstringFromPath(wrapper, kmer_t(0), joins, simplitigs, of, nullptr, t.k, t.complements);

            EXPECT_EQ(t.wantResult, of.str());
            EXPECT_EQ(t.wantResult.size(), gotLength);
        }
    }

    TEST(Global, SuperstringFromPathMaximizingOnes) {
        struct TestCase {
            std::vector<size_t> vertices;
            std::vector<int> overlaps;
            std::vector<std::string> kMers;
            int k;
            std::string wantResult;
            std::string wantMaxOne;
            bool complements;
        };
        std::vector<TestCase> tests = {
                // The k-mer CGT between the first two simplitigs and the k-mers ACG and CGT between the last two
                // are represented.
                {{0, 1, 2}, {1, 0}, {"ACG", "GTA", "CGT"}, 3, "AcGtaCgt", "ACGtACgt\n", false},
                // The k-mer ACG between the simplitigs is the reverse complement of CGT.
                {{0, 1, 2}, {1, 0}, {"TAC", "CGA", "CGT"}, 3, "TaCgaCgt", "TACgACgt\n", true},
                {{0, 1, 2}, {1, 0}, {"TAC", "CGA", "CGT"}, 3, "TaCgaCgt", "TaCgaCgt\n", false},
                // No represented k-mer between the simplitigs.
                {{0, 1}, {1}, {"ACCG", "GTT"}, 3, "ACcGtt", "ACcGtt\n", true},
        };

        for (auto t : tests) {
            std::stringstream of, maskf;
            PackedSequences simplitigs = simplitigs_from_strings(t.kMers);
            SimplitigJoins joins = JoinsFromPath(t.kMers.size(), t.vertices, t.overlaps);

            SuperstringFromPath(wrapper, kmer_t(0), joins, simplitigs, of, &maskf, t.k, t.complements);

            EXPECT_EQ(t.wantResult, of.str());
            EXPECT_EQ(t.wantMaxOne, maskf.str());
        }
    }

    TEST(Global, OverlapHamiltonianPath) {
        struct TestCase {
            std::vector<std::string> kMers;
            overlapPath wantResult;
            int k;
            bool complements;
            bool lower_bound;
        };
        std::vector<TestCase> tests = {
                {
                        {"AT"},
                        {{(size_t)-1, (size_t)-1}, {(byte)-1, (byte)-1}},
                        2,
                        true,
                        false,
                },
                {
                        {"ACG", "TAC", "GGC"},
                        {{2, 0, (size_t)-1}, {1, 2, (byte)-1}},
                        3,
                        false,
                        false,
                },
                {
                        {"ACAA", "ATTT", "AACA"},
                        {{4, 3, 0, 5, (size_t)-1, (size_t)-1}, {2, 2, 3, 3, (byte)-1, (byte)-1}},
                        4,
                        true,
                        false,
                },
                {
                        {"ACG", "CGT", "TAA"},
                        {{1, 2, 0}, {2, 1, 1}},
                        3,
                        false,
                        true,
                },
                {
                        {"ACGT", "TAA"},
                        {{1, 0}, {1, 1}},
                        3,
                        false,
                        true,
                },
                {
                        {"ACC", "CGG"},
                        {{3, 2, 0, 1}, {2, 2, 0, 2}},
                        3,
                        true,
                        true,
                },
        };

        for (auto t : tests) {
            PackedSequences simplitigs = simplitigs_from_strings(t.kMers);
            for (bool wide_ids : {false, true}) {
                SimplitigJoins joins = OverlapHamiltonianPath(simplitigs, t.k, t.complements, t.lower_bound, wide_ids);
                overlapPath got = joins.ToOverlapPath(t.complements);
                EXPECT_EQ(t.wantResult.first, got.first);
                EXPECT_EQ(t.wantResult.second, got.second);
                EXPECT_EQ("", VerifyJoins(t.kMers, t.k, t.complements, t.lower_bound, joins));
            }
        }
    }

    TEST(Global, OverlapHamiltonianPathInvalidInput) {
        EXPECT_THROW(OverlapHamiltonianPath(simplitigs_from_strings({"ACGT", "ACG"}), 4, true), std::invalid_argument);
        EXPECT_THROW(OverlapHamiltonianPath(simplitigs_from_strings({"ACGT"}), 0, true), std::invalid_argument);
        EXPECT_THROW(OverlapHamiltonianPath(simplitigs_from_strings({"ACGT"}), 128, true), std::invalid_argument);
    }

    // The results for random inputs are checked by an independent implementation of the conditions which the result of
    // the greedy algorithm has to satisfy; the results themselves depend on the order of processing equally good joins.
    TEST(Global, OverlapHamiltonianPathRandom) {
        std::mt19937_64 random(2024);
        const std::vector<int> ks = {1, 2, 3, 4, 5, 8, 12, 16, 17, 31, 32, 33, 34, 35, 47, 63, 64, 65, 66, 67, 96, 97, 98, 99, 126, 127};
        for (int iteration = 0; iteration < 260; ++iteration) {
            int k = iteration < 2 * (int)ks.size() ? ks[iteration % ks.size()] : 2 + random() % 14;
            size_t n = iteration % 7 == 0 ? 1 + random() % 4 : 1 + random() % 100;
            std::vector<std::string> strings = RandomSimplitigs(random, k, n, iteration % 5);
            PackedSequences simplitigs = simplitigs_from_strings(strings);
            for (int variant = 0; variant < 8; ++variant) {
                bool complements = variant & 1, lower_bound = variant & 2, wide_ids = variant & 4;
                SimplitigJoins joins = OverlapHamiltonianPath(simplitigs, k, complements, lower_bound, wide_ids);
                ASSERT_EQ("", VerifyJoins(strings, k, complements, lower_bound, joins))
                        << "k=" << k << " n=" << strings.size() << " iteration=" << iteration << " variant=" << variant;
                if (lower_bound || k > TEST_MAX_K) continue;

                // The masked superstring represents exactly the k-mers of the simplitigs.
                std::stringstream of, maskf;
                size_t length = SuperstringFromPath(wrapper, kmer_t(0), joins, simplitigs, of, wide_ids ? &maskf : nullptr, k, complements);
                std::string superstring = of.str();
                ASSERT_EQ(superstring.size(), length);
                auto canonical = [&](const std::string &kmer) { return complements ? std::min(kmer, GlobalTestReverseComplement(kmer)) : kmer; };
                std::string upper = superstring;
                for (char &c : upper) c = toupper(c);
                std::multiset<std::string> want, got;
                for (auto &s : strings) for (size_t i = 0; i + k <= s.size(); ++i) want.insert(canonical(s.substr(i, k)));
                for (size_t i = 0; i < superstring.size(); ++i) {
                    if (!isupper(superstring[i])) continue;
                    ASSERT_LE(i + k, superstring.size());
                    got.insert(canonical(upper.substr(i, k)));
                }
                ASSERT_EQ(want, got) << "k=" << k << " iteration=" << iteration << " variant=" << variant;
                if (wide_ids) {
                    // The mask maximizing the number of ones.
                    std::string max_one = maskf.str();
                    ASSERT_FALSE(max_one.empty());
                    ASSERT_EQ('\n', max_one.back());
                    max_one.pop_back();
                    ASSERT_EQ(superstring.size(), max_one.size());
                    for (size_t i = 0; i < max_one.size(); ++i) {
                        ASSERT_EQ(upper[i], toupper(max_one[i]));
                        bool represented = i + k <= max_one.size() && want.count(canonical(upper.substr(i, k)));
                        ASSERT_EQ(represented, (bool)isupper(max_one[i])) << "k=" << k << " iteration=" << iteration << " position " << i;
                    }
                }
            }
        }
    }

    // A larger input, for which the lists of the algorithm consist of more blocks.
    TEST(Global, OverlapHamiltonianPathLarge) {
        std::mt19937_64 random(7);
        for (int k : {9, 21, 40}) {
            std::vector<std::string> strings = RandomSimplitigs(random, k, 40000, 1);
            PackedSequences simplitigs = simplitigs_from_strings(strings);
            for (bool complements : {true, false}) {
                SimplitigJoins joins = OverlapHamiltonianPath(simplitigs, k, complements);
                ASSERT_EQ("", VerifyJoins(strings, k, complements, false, joins)) << "k=" << k << " complements=" << complements;

                // The order of the simplitigs on the path is the one obtained by following the joins one by one.
                size_t vertex = 0;
                while (!joins.is_free(vertex)) ++vertex;
                std::vector<size_t> want, got;
                for (;;) {
                    want.push_back(vertex);
                    size_t exit = joins.opposite(vertex);
                    if (joins.is_free(exit)) break;
                    vertex = joins.partner(exit);
                }
                ForEachSimplitigOnPath(joins, complements, [&](size_t index, bool reversed, int previous_overlap, int next_overlap) {
                    size_t entered = reversed ? index + strings.size() : index;
                    ASSERT_EQ(got.empty() ? -1 : joins.overlap(entered), previous_overlap);
                    ASSERT_EQ(joins.is_free(joins.opposite(entered)) ? -1 : joins.overlap(joins.opposite(entered)), next_overlap);
                    got.push_back(entered);
                }, &simplitigs);
                ASSERT_EQ(want, got);
            }
            // The cycle cover for the lower bound.
            SimplitigJoins cycle_cover = OverlapHamiltonianPath(simplitigs, k, true, true);
            ASSERT_EQ("", VerifyJoins(strings, k, true, true, cycle_cover)) << "k=" << k;
        }
    }

    /// Sets the parameters of the greedy algorithm so that also small inputs are split into many blocks and parts
    /// for the threads; restores the original ones at the end.
    struct SmallGreedyParts {
        greedy_detail::GreedyParameters saved = greedy_detail::GreedyParams();
        SmallGreedyParts(size_t block_entries, size_t part_min_entries, size_t build_min_sequences) {
            greedy_detail::GreedyParameters &parameters = greedy_detail::GreedyParams();
            parameters.block_entries = block_entries;
            parameters.part_min_entries = part_min_entries;
            parameters.build_min_sequences = build_min_sequences;
            parameters.parts_per_thread = 5;
        }
        ~SmallGreedyParts() { greedy_detail::GreedyParams() = saved; }
    };

    // With several threads, the joins depend on the order in which the threads make them, but they always have to
    // be a result of the greedy algorithm.
    TEST(Global, OverlapHamiltonianPathThreads) {
        std::mt19937_64 random(4096);
        const std::vector<int> ks = {1, 2, 3, 5, 8, 13, 17, 31, 32, 33, 34, 47, 64, 65, 66, 97, 127};
        for (int iteration = 0; iteration < 170; ++iteration) {
            int k = iteration < 2 * (int)ks.size() ? ks[iteration % ks.size()] : 2 + random() % 14;
            size_t n = iteration % 9 == 0 ? 1 + random() % 4 : 1 + random() % 300;
            std::vector<std::string> strings = RandomSimplitigs(random, k, n, iteration % 5);
            PackedSequences simplitigs = simplitigs_from_strings(strings);
            SmallGreedyParts small(1 + random() % 40, 1 + random() % 30, 1 + random() % 20);
            ScopedThreads threads(2 + random() % 7);
            for (int variant = 0; variant < 8; ++variant) {
                bool complements = variant & 1, lower_bound = variant & 2, wide_ids = variant & 4;
                SimplitigJoins joins = OverlapHamiltonianPath(simplitigs, k, complements, lower_bound, wide_ids);
                ASSERT_EQ("", VerifyJoins(strings, k, complements, lower_bound, joins))
                        << "k=" << k << " n=" << strings.size() << " iteration=" << iteration << " variant=" << variant
                        << " threads=" << Threads();
            }
        }
    }

    // Larger inputs with many joins made by the threads at the same time.
    TEST(Global, OverlapHamiltonianPathThreadsLarge) {
        std::mt19937_64 random(11);
        for (int round = 0; round < 12; ++round) {
            const int k = std::vector<int>{9, 21, 40, 4, 12, 31}[round % 6];
            // Parts of genomes (many joins with the largest overlap), k-mers, or low-complexity sequences.
            const int kind = std::vector<int>{1, 4, 2, 1}[round % 4];
            std::vector<std::string> strings = RandomSimplitigs(random, k, 30000, kind);
            PackedSequences simplitigs = simplitigs_from_strings(strings);
            SmallGreedyParts small(round % 3 == 0 ? 64 : 1 << 10, 256, 512);
            ScopedThreads threads(8);
            for (bool complements : {true, false}) {
                SimplitigJoins joins = OverlapHamiltonianPath(simplitigs, k, complements);
                ASSERT_EQ("", VerifyJoins(strings, k, complements, false, joins))
                        << "k=" << k << " round=" << round << " complements=" << complements;
            }
            SimplitigJoins cycle_cover = OverlapHamiltonianPath(simplitigs, k, true, true);
            ASSERT_EQ("", VerifyJoins(strings, k, true, true, cycle_cover)) << "k=" << k << " round=" << round;
        }
    }

    // For the same joins, the masked superstring (also with the mask maximizing ones) written in batches by several
    // threads is the same as the one written by a single thread, and so is the order of the simplitigs on the path.
    TEST(Global, SuperstringFromPathThreads) {
        std::mt19937_64 random(77);
        for (int k : {9, 21}) {
            if (k > TEST_MAX_K) continue;
            std::vector<std::string> strings = RandomSimplitigs(random, k, 40000, 1);
            PackedSequences simplitigs = simplitigs_from_strings(strings);
            for (bool complements : {true, false}) {
                SimplitigJoins joins = OverlapHamiltonianPath(simplitigs, k, complements);
                std::string want, want_max_one;
                std::vector<size_t> want_order;
                size_t want_length = 0;
                for (int threads : {1, 2, 3, 8}) {
                    ScopedThreads scoped(threads);
                    std::stringstream of, of_with_mask, maskf;
                    size_t length = SuperstringFromPath(wrapper, kmer_t(0), joins, simplitigs, of, nullptr, k, complements);
                    SuperstringFromPath(wrapper, kmer_t(0), joins, simplitigs, of_with_mask, &maskf, k, complements);
                    std::vector<size_t> order;
                    ForEachSimplitigOnPath(joins, complements, [&](size_t index, bool reversed, int, int) {
                        order.push_back(2 * index + reversed);
                    });
                    if (threads == 1) {
                        want = of.str();
                        want_max_one = maskf.str();
                        want_order = order;
                        want_length = length;
                        ASSERT_EQ(want.size(), length);
                        ASSERT_EQ(strings.size(), order.size());
                    }
                    ASSERT_EQ(want_length, length);
                    ASSERT_TRUE(want == of.str()) << "k=" << k << " threads=" << threads;
                    ASSERT_TRUE(want == of_with_mask.str()) << "k=" << k << " threads=" << threads;
                    ASSERT_TRUE(want_max_one == maskf.str()) << "k=" << k << " threads=" << threads;
                    ASSERT_TRUE(want_order == order) << "k=" << k << " threads=" << threads;
                }
            }
        }
    }

    TEST(Global, RadixSort) {
        std::mt19937_64 random(3);
        typedef greedy_detail::Entry<uint64_t, uint32_t> NarrowEntry;
        typedef greedy_detail::Entry<greedy_detail::WideKey<3>, uint64_t> WideEntry;
        RawVector<NarrowEntry> narrow_buffer;
        RawVector<WideEntry> wide_buffer;
        for (size_t count : {0, 1, 2, 47, 48, 49, 100, 1000, 5000, 100000}) {
            for (int distinct_bits : {0, 1, 3, 10, 40, 64}) {
                // Keys with the given number of random bits at random positions; the other bits are the same.
                uint64_t varying = 0;
                for (int i = 0; i < distinct_bits; ++i) varying |= uint64_t(1) << (distinct_bits == 64 ? i : random() % 64);
                const uint64_t fixed = random() & ~varying;
                std::vector<NarrowEntry> narrow(count);
                std::vector<WideEntry> wide(count);
                for (size_t i = 0; i < count; ++i) {
                    narrow[i].key = fixed | (random() & varying);
                    narrow[i].id = i;
                    for (int w = 0; w < 3; ++w) wide[i].key.words[w] = (w == 1 ? fixed : 0) | (random() & varying);
                    wide[i].id = i;
                }
                auto want_narrow = narrow;
                std::stable_sort(want_narrow.begin(), want_narrow.end(), [](const NarrowEntry &a, const NarrowEntry &b) { return a.key < b.key; });
                greedy_detail::RadixSort(narrow.data(), count, 64, 0, narrow_buffer);
                // (The fields of the entries are not aligned, so they are copied before being compared.)
                for (size_t i = 0; i < count; ++i) {
                    const uint64_t want_key = want_narrow[i].key, got_key = narrow[i].key;
                    ASSERT_EQ(want_key, got_key) << count << " " << distinct_bits;
                }
                std::vector<bool> seen(count, false);
                for (size_t i = 0; i < count; ++i) {
                    const uint32_t id = narrow[i].id;
                    ASSERT_FALSE(seen[id]);
                    seen[id] = true;
                }
                auto want_wide = wide;
                std::stable_sort(want_wide.begin(), want_wide.end(), [](const WideEntry &a, const WideEntry &b) { return a.key < b.key; });
                greedy_detail::RadixSort(wide.data(), count, 192, 0, wide_buffer);
                for (size_t i = 0; i < count; ++i) ASSERT_TRUE(want_wide[i].key == wide[i].key) << count << " " << distinct_bits;
            }
        }
    }

    TEST(Global, Global) {
        struct TestCase {
            std::string wantResult;
            int k;
            std::vector<std::string> input;
            bool complements;
        };
        std::vector<TestCase> tests = {
                {"TACgt", 3, {"CGT", "TAC", "ACG"}, false},
                {"ACGT", 1, {"ACGT"}, false},
                {"ACgTtt", 3, {"CGT", "TTT", "ACG"}, false},
                {"ACgTtt", 3, {"ACGT", "TTT"}, false},
                {"TActt", 4, {"TACT", "ACTT"}, false},
                {"TActTaaGgac", 4, {"TACT", "ACTT", "GGAC", "TAAG"}, false},
                {"TTtcttttttttttttttttttttttttttga", 31, {"TTTCTTTTTTTTTTTTTTTTTTTTTTTTTTG", "TTCTTTTTTTTTTTTTTTTTTTTTTTTTTGA"}, false},
                {"AtTTgtt", 4, {"ACAA", "ATTT", "AACA"}, true},
        };

        for (auto &&t : tests) {
            std::stringstream of;

            Global(wrapper, kmer_t(0), simplitigs_from_strings(t.input), of, nullptr, t.k, t.complements);

            EXPECT_EQ(t.wantResult, of.str());
        }
    }
}
