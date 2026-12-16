#pragma once
#include "../src/masks.h"

#include "kmer_types.h"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <random>
#include <sstream>
#include <vector>
#include <string>
#include <filesystem>

#include "gtest/gtest.h"

namespace {

// Retrieving current path on Windows does not work as on linux
// therefore the following unittest is linux-specific.
#ifdef __unix__

    TEST(Masks, OptimizeOnes) {
        std::string path = std::filesystem::current_path();
        path += "/tests/testdata/masktest.fa";

        struct TestCase {
            std::vector<kmer_t> kMers;
            int k;
            bool complements;
            bool minimize;
            std::string wantResult;
        };
        std::vector<TestCase> tests = {
                {
                    {KMerToNumber({"ACG"}), KMerToNumber({"CGT"}), KMerToNumber({"TAA"})},
                    3, false, true,
                    ">superstring reoptimized=min-one\nACgTaacgt\n"
                },
                {
                    {KMerToNumber({"ACG"}), KMerToNumber({"CGT"}), KMerToNumber({"TAA"})},
                    3, false, false,
                    ">superstring reoptimized=max-one\nACgTaACgt\n"
                },
                {
                    {KMerToNumber({"ACG"}), KMerToNumber({"TAA"})},
                    3, true, true,
                    ">superstring reoptimized=min-one\nAcgTaacgt\n"
                },
                {
                    {KMerToNumber({"ACG"}), KMerToNumber({"TAA"})},
                    3, true, false,
                    ">superstring reoptimized=max-one\nACgTaACgt\n"
                },
        };

        for (auto &t : tests) {
            std::stringstream of;
            auto masked_superstring = ReadMaskedSuperstring(path);
            auto kMersDict = wrapper.kh_init_set();
            int ret;
            for (auto &kMer : t.kMers) wrapper.kh_put_to_set(kMersDict, kMer, &ret);

            OptimizeOnes(masked_superstring, of, kMersDict, wrapper, kmer_t (0), t.k, t.complements, t.minimize);
            kseq_destroy(masked_superstring);

            EXPECT_EQ(t.wantResult, of.str());
        }
    }

    /// Call run(masked superstring) for the single record of the given FASTA file.
    template <typename RunF>
    void WithMaskedSuperstring(const std::string &path, RunF &&run) {
        gzFile file = gzopen(path.c_str(), "r");
        ASSERT_NE(file, nullptr);
        kseq_t *masked_superstring = kseq_init(file);
        kseq_read(masked_superstring);
        run(masked_superstring);
        kseq_destroy(masked_superstring);
        gzclose(file);
    }

    /// The result of OptimizeOnes for the given file with a masked superstring.
    std::string OptimizeOnesByHashing(const std::string &path, int k, bool complements, bool minimize) {
        std::stringstream of;
        WithMaskedSuperstring(path, [&](kseq_t *masked_superstring) {
            auto kMersDict = wrapper.kh_init_set();
            AddKMers(kMersDict, wrapper, kmer_t(0), masked_superstring->seq.l, masked_superstring->seq.s, k, complements, true);
            OptimizeOnes(masked_superstring, of, kMersDict, wrapper, kmer_t(0), k, complements, minimize);
            wrapper.kh_destroy_set(kMersDict);
        });
        return of.str();
    }

    TEST(Masks, OptimizeOnesInParallel) {
        std::string path = (std::filesystem::temp_directory_path() / "kmercamel_masks_parallel_test.fa").string();
        auto optimize = [&](const std::string &masked, int k, bool complements, bool minimize, int threads) {
            {
                std::ofstream out(path);
                out << ">superstring some comment\n" << masked << "\n";
            }
            ScopedThreads scoped(threads);
            std::stringstream of;
            WithMaskedSuperstring(path, [&](kseq_t *masked_superstring) {
                OptimizeOnesInParallel<kmer_t>(masked_superstring, of, k, complements, minimize);
            });
            return of.str();
        };
        const std::string header = ">superstring reoptimized=";
        // The represented k-mers are those of the test OptimizeOnes.
        for (int threads : {1, 3}) {
            EXPECT_EQ(header + "min-one some comment\nACgTaacgt\n", optimize("ACgTaACgt", 3, false, true, threads));
            EXPECT_EQ(header + "max-one some comment\nACgTaACgt\n", optimize("ACgTaacgt", 3, false, false, threads));
            EXPECT_EQ(header + "min-one some comment\nAcgTaacgt\n", optimize("AcgTaACgt", 3, true, true, threads));
            EXPECT_EQ(header + "max-one some comment\nACgTaACgt\n", optimize("acgTaAcgt", 3, true, false, threads));
            // No represented k-mers, and superstrings which are too short.
            EXPECT_EQ(header + "max-one some comment\nacgtaacgt\n", optimize("acgtaacgt", 3, true, false, threads));
            EXPECT_EQ(header + "min-one some comment\nacgtaacgt\n", optimize("acgtaacgt", 3, false, true, threads));
            EXPECT_EQ(header + "max-one some comment\nacgt\n", optimize("ACGT", 5, true, false, threads));
            EXPECT_EQ(header + "min-one some comment\nAcgt\n", optimize("ACGT", 4, false, true, threads));
            EXPECT_EQ(header + "min-one some comment\n\n", optimize("", 4, false, true, threads));
            EXPECT_THROW(optimize("ACGTNACGT", 3, true, false, threads), std::invalid_argument);
        }

        // Random masked superstrings (with many repeated k-mers for the small values of k, also in different batches
        // of the output): the result is the same as with the hash table, for any number of threads.
        std::mt19937 generator(11);
        const int max_k = int(sizeof(kmer_t)) * 4 - 1;
        const std::vector<int> ks = {1, 2, 3, 5, 9, 11, 16, max_k};
        for (int test = 0; test < 34; ++test) {
            const int k = ks[test % ks.size()];
            const bool complements = (test / ks.size()) % 2 == 0;
            // Two of the superstrings are long enough for several batches.
            const size_t length = test == 4 || test == 13 ? 1400000 + generator() % 1000 : generator() % (test % 3 == 0 ? 60 : 5000);
            std::string masked(length, 'A');
            bool upper = true;
            for (char &c : masked) {
                if (generator() % 6 == 0) upper = generator() % 2 == 0;
                c = (upper ? "ACGT" : "acgt")[generator() % 4];
            }
            {
                std::ofstream out(path);
                out << ">superstring some comment\n" << masked << "\n";
            }
            for (bool minimize : {false, true}) {
                const std::string want = length + 1 >= size_t(k) ? OptimizeOnesByHashing(path, k, complements, minimize) : "";
                for (int threads : {1, 4}) {
                    const std::string got = optimize(masked, k, complements, minimize, threads);
                    // (For a superstring shorter than k - 1, the hash table version does not print the superstring.)
                    if (length + 1 >= size_t(k)) {
                        EXPECT_TRUE(want == got) << "k=" << k << " complements=" << complements << " minimize=" << minimize
                                                 << " threads=" << threads << " length=" << length;
                    } else {
                        std::string lower = masked;
                        for (char &c : lower) c = char(std::tolower(c));
                        EXPECT_EQ(header + (minimize ? "min-one" : "max-one") + " some comment\n" + lower + "\n", got);
                    }
                }
            }
        }

        // The whole command, which uses the sorted set for these two kinds of masks.
        {
            std::ofstream out(path);
            out << ">superstring\nAcgTaACgt\n";
        }
        for (std::string algorithm : {"min-one", "max-one"}) {
            ScopedThreads scoped(2);
            std::stringstream of;
            EXPECT_EQ(0, Optimize(wrapper, kmer_t(0), algorithm, path, of, 3, true));
            EXPECT_EQ(">superstring reoptimized=" + algorithm + "\n" + (algorithm == "min-one" ? "AcgTaacgt" : "ACgTaACgt") + "\n", of.str());
        }
        std::filesystem::remove(path);
    }

    TEST(Mask, OptimizeRuns) {
        std::string path = std::filesystem::current_path();

        struct TestCase {
            std::vector<kmer_t> kMers;
            int k;
            bool complements;
            bool approximate;
            std::string relativePath;
            std::string wantResult;
        };
        std::vector<TestCase> tests = {
                {
                        {
                            KMerToNumber({"AC"}),
                            KMerToNumber({"CG"}),
                            KMerToNumber({"GT"}),
                            KMerToNumber({"TT"}),
                            KMerToNumber({"AT"})
                        },
                        2, false, false,
                        "/tests/testdata/runstest.fa",
                        ">superstring reoptimized=min-run\nacgcgttACGtATt\n"
                },
                {
                        {
                                KMerToNumber({"AC"}),
                                KMerToNumber({"CG"}),
                                KMerToNumber({"GT"}),
                                KMerToNumber({"TT"}),
                                KMerToNumber({"AT"})
                        },
                        2, false, true,
                        "/tests/testdata/runstest.fa",
                        ">superstring reoptimized=approx-min-run\nACgCGTtACGtATt\n"
                },
                {
                        {
                                KMerToNumber({"ACT"}),
                                KMerToNumber({"CTA"}),
                                KMerToNumber({"GTA"})
                        },
                        3, true, false,
                        "/tests/testdata/runstest2.fa",
                        ">superstring reoptimized=min-run\nACTAGta\n"
                },
        };

        for (auto &t : tests) {
            std::stringstream of;
            auto totalPath = path + t.relativePath;
            auto masked_superstring = ReadMaskedSuperstring(totalPath);
            auto kMersDict = wrapper.kh_init_set();
            int ret;
            for (auto &kMer : t.kMers) wrapper.kh_put_to_set(kMersDict, kMer, &ret);

            OptimizeRuns(wrapper, kmer_t (0), masked_superstring, kMersDict, of, t.k, t.complements, t.approximate);

            EXPECT_EQ(t.wantResult, of.str());
        }
    }
#endif
}
