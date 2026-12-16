#pragma once
#include "../src/simplitigs.h"

#include <cstdio>
#include <filesystem>
#include <fstream>

#include "kmer_types.h"

#include <random>

#include "gtest/gtest.h"
typedef unsigned char byte;
namespace {
    /// Return the reverse complement of the nucleotides encoded as 0 to 3.
    std::vector<uint8_t> codes_reverse_complement(const std::vector<uint8_t> &codes) {
        std::vector<uint8_t> result(codes.rbegin(), codes.rend());
        for (uint8_t &code : result) code = 3 - code;
        return result;
    }

    std::vector<uint8_t> codes_from_string(const std::string &sequence) {
        std::vector<uint8_t> codes;
        for (char c : sequence) codes.push_back(nucleotideToInt[(uint8_t)c]);
        return codes;
    }

    std::vector<std::string> simplitigs_to_strings(const PackedSequences &simplitigs) {
        std::vector<std::string> result;
        for (size_t i = 0; i < simplitigs.size(); ++i) result.push_back(simplitigs.to_string(i));
        return result;
    }

    TEST(Simplitigs, SimplitigsFromStrings) {
        std::vector<std::string> strings = {"AGGC", "ATG", "A"};
        PackedSequences simplitigs = simplitigs_from_strings(strings);
        EXPECT_EQ(strings, simplitigs_to_strings(simplitigs));
        EXPECT_THROW(simplitigs_from_strings({"ACGT", "ANT"}), std::invalid_argument);
    }

    TEST(Simplitigs, KmersInSimplitig) {
        struct TestCase {
            std::string simplitig;
            int k;
            size_t want_result;
        };
        std::vector<TestCase> tests = {
                {"AGGC", 1, 4},
                {"AGGC", 2, 3},
                {"AGGC", 3, 2},
                {"AGGC", 4, 1},
                {"ATG", 2, 2},
        };

        for (auto t : tests) {
            PackedSequences simplitigs = simplitigs_from_strings({"ACGTAC", t.simplitig});

            size_t got_result = kmers_in_simplitig(simplitigs, 1, t.k);

            EXPECT_EQ(t.want_result, got_result);
        }
    }

    TEST(Simplitigs, SimplitigsToKmerVec) {
        struct TestCase {
            std::vector<std::string> simplitigs;
            int k;
            std::vector<kmer_t> want_result;
        };
        std::vector<TestCase> tests = {
                {{"AGGC"}, 2, {0b0010, 0b1010, 0b1001}},
                {{"AGGC", "ATG"}, 3, {0b001010, 0b101001, 0b001110}},
                {{"AGGC", "ATG"}, 4, {0b00101001}},
                {{"ATG"}, 4, {}},
        };

        for (auto t : tests) {
            PackedSequences simplitigs = simplitigs_from_strings(t.simplitigs);

            auto got_result = simplitigs_to_kmer_vec(kmer_t(0), simplitigs, t.k, 4);

            EXPECT_EQ(t.want_result, got_result);

            // The same k-mers as a set.
            auto kmers = wrapper.kh_init_set();
            fill_kmers(kmers, wrapper, kmer_t(0), simplitigs, t.k);
            auto got_set = kMersToVec(kmers, kmer_t(0));
            std::sort(got_set.begin(), got_set.end());
            std::sort(t.want_result.begin(), t.want_result.end());
            EXPECT_EQ(t.want_result, got_set);
            wrapper.kh_destroy_set(kmers);
        }
    }

#ifdef __unix__
    TEST(Simplitigs, SimplitigsFromFasta) {
        std::string path = (std::filesystem::temp_directory_path() / "kmercamel_simplitigs_test.fa").string();
        {
            std::ofstream out(path);
            // Short sequences are skipped and the others are split at characters other than ACGT.
            out << ">1\nACGTAC\n>2\nAC\n>3 multi-line\nACG\nTTT\n>4\nacgtNNACNTTTTNGGG\n>5\nNNN\n";
        }
        struct TestCase {
            int k;
            std::vector<std::string> want_result;
        };
        std::vector<TestCase> tests = {
                {3, {"ACGTAC", "ACGTTT", "ACGT", "TTTT", "GGG"}},
                {4, {"ACGTAC", "ACGTTT", "ACGT", "TTTT"}},
                {5, {"ACGTAC", "ACGTTT"}},
                {7, {}},
        };

        for (auto t : tests) {
            for (int threads : {1, 2, 4}) {
                ScopedThreads scoped(threads);
                auto got_result = simplitigs_from_fasta(path, t.k);

                EXPECT_EQ(t.want_result, simplitigs_to_strings(got_result)) << "threads=" << threads;
            }
        }
        std::remove(path.c_str());
    }

    // A larger file read by several threads in many chunks gives the same simplitigs as when read by one thread.
    TEST(Simplitigs, SimplitigsFromFastaThreads) {
        std::string path = (std::filesystem::temp_directory_path() / "kmercamel_simplitigs_threads_test.fa").string();
        std::mt19937_64 random(21);
        {
            std::ofstream out(path);
            for (int i = 0; i < 60000; ++i) {
                out << ">" << i << " LN:i:0\n";
                const size_t length = random() % 12 == 0 ? random() % 2000 : random() % 90;
                std::string sequence(length, 'A');
                for (char &c : sequence) c = (random() % 3000 == 0) ? 'N' : "ACGT"[random() % 4];
                out << sequence << "\n";
            }
        }
        for (int k : {5, 31}) {
            std::vector<std::string> want;
            {
                ScopedThreads scoped(1);
                want = simplitigs_to_strings(simplitigs_from_fasta(path, k));
            }
            ASSERT_GT(want.size(), size_t(10000));
            for (int threads : {2, 3, 8}) {
                ScopedThreads scoped(threads);
                PackedSequences got = simplitigs_from_fasta(path, k);
                ASSERT_EQ(want.size(), got.size());
                ASSERT_TRUE(want == simplitigs_to_strings(got)) << "k=" << k << " threads=" << threads;
            }
        }
        std::remove(path.c_str());
    }
#endif

    TEST(Local, NextSimplitig) {
        struct TestCase {
            std::vector<kmer_t> kmers;
            int k;
            bool complements;
            std::string want_simplitig;
            // Sorted k-mers.
            std::vector<kmer_t> want_kmers;
        };
        std::vector<TestCase> tests = {
                // {ACAA, AACA}
                {{0b00010000,  0b00000100}, 4, false,
                 "AACAA", {},},
                // {ACAA, ATTT, TGTT, AAAT, TTGT, AACA}
                {{0b00010000, 0b00000011, 0b00000100}, 4, true,
                 "AACAA", {0b00000011},},
        };

        for (auto &&t: tests) {
            std::stringstream of;
            auto kmers = wrapper.kh_init_set();
            int ret;
            for (auto &&kmer : t.kmers) wrapper.kh_put_to_set(kmers, kmer, &ret);

            std::vector<uint8_t> got_simplitig, working_space;
            if (t.complements) next_simplitig<true>(kmers, wrapper, t.kmers.front(), t.k, got_simplitig, working_space);
            else next_simplitig<false>(kmers, wrapper, t.kmers.front(), t.k, got_simplitig, working_space);

            auto remaining_kmers = kMersToVec(kmers, kmer_t(0));
            std::sort(remaining_kmers.begin(), remaining_kmers.end());

            EXPECT_EQ(t.want_kmers, remaining_kmers);
            // Check that a valid superstring was returned.
            auto want_simplitig = codes_from_string(t.want_simplitig);
            bool valid = want_simplitig == got_simplitig;
            if (t.complements) valid |= codes_reverse_complement(want_simplitig) == got_simplitig;
            if (!valid) {
                EXPECT_EQ(want_simplitig, got_simplitig);
            }
        }
    }

    TEST(Simplitigs, GetSimplitigs) {
        struct TestCase {
            std::vector<kmer_t> kmers;
            int k;
            bool complements;
            std::vector<std::string> want_simplitigs;
        };
        std::vector<TestCase> tests = {
                {{KMerToNumber(KMer{"GCT"}), KMerToNumber(KMer{"TAA"}), KMerToNumber(KMer{"AAA"})}, 3, false, {"GCT", "TAAA"}},
                {{KMerToNumber(KMer{"TAA"}), KMerToNumber(KMer{"AAA"}), KMerToNumber(KMer{"GCT"})}, 3, false, {"GCT", "TAAA"}},
                {{KMerToNumber(KMer{"TTTCTTTTTTTTTTTTTTTTTTTTTTTTTTG"}), KMerToNumber(KMer{"TTCTTTTTTTTTTTTTTTTTTTTTTTTTTGA"})}, 31, false,
                 {"TTTCTTTTTTTTTTTTTTTTTTTTTTTTTTGA"}},
        };

        for (auto t: tests) {
            std::stringstream of;
            auto kmers = wrapper.kh_init_set();
            int ret;
            for (auto &&kmer : t.kmers) wrapper.kh_put_to_set(kmers, kmer, &ret);

            auto got_result = simplitigs_to_strings(get_simplitigs(kmers, wrapper, kmer_t(0), t.k, t.complements));
            sort(got_result.begin(), got_result.end(), [](const std::string &a, const std::string &b) {return a.size() < b.size();});

            EXPECT_EQ(t.want_simplitigs, got_result);
        }
    }
}
