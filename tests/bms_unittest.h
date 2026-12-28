#pragma once
#include "../src/bms.h"

#include "kmer_types.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <random>
#include <set>
#include <sstream>

#include "gtest/gtest.h"

namespace {
    TEST(BMS, ParseUnitigAbundance) {
        struct TestCase {
            std::string comment;
            int64_t wantResult;
        };
        std::vector<TestCase> tests = {
                {"ka:f:5.0", 50},
                {"ka:f:3.6   L:-:109:-  L:+:206:- ", 36},
                {"LN:i:4 KC:i:6 km:f:3.0", 30},
                // ka:f: takes precedence over km:f:.
                {"km:f:1.0 ka:f:2.26", 23},
                {"ka:f:12", 120},
                {"ka:f:0.04", 0},
                {"ka:f:0.05", 1},
                {"ka:f:1e2", 1000},
                {"ka:f:123456789012345.5", 1234567890123455},
                {"ka:f:7.", 70},
                // The tag has to start a token.
                {"xka:f:1.0 ka:f:2.0", 20},
                {"KC:i:100\tkm:f:17.5\tL:+:1:-", 175},
        };
        for (auto &t : tests) {
            EXPECT_EQ(t.wantResult, ParseUnitigAbundance(t.comment)) << t.comment;
            // The comment may be followed by other characters.
            std::string longer = t.comment + "\n>next 9.9";
            EXPECT_EQ(t.wantResult, ParseUnitigAbundance(longer.data(), t.comment.size())) << t.comment;
        }
        for (std::string invalid : {"", "LN:i:4", "ka:f:", "ka:f:x", "ka:f:1.5x", "xka:f:1.0", "ka:f:inf", "ka:f:nan", "ka:f:1.0.0"}) {
            EXPECT_THROW(ParseUnitigAbundance(invalid), std::invalid_argument) << invalid;
        }
    }

    TEST(BMS, BMS) {
        struct TestCase {
            std::vector<std::string> unitigs;
            int k;
            bool complements;
            std::string wantSuperstring, wantMask, wantJoins, wantAbundances;
        };
        std::vector<TestCase> tests = {
                // TAC -> ACG by overlap 2 and ACG -> GGC by overlap 1.
                {{"ACG", "TAC", "GGC"}, 3, false, "TACGGC\n", "110100\n", "010000\n", "20\n10\n30\n"},
                {{"TACG"}, 3, true, "TACG\n", "1100\n", "0000\n", "10\n"},
                {{"AAA", "CCC"}, 3, false, "AAACCC\n", "100100\n", "000000\n", "10\n20\n"},
        };
        for (auto &t : tests) {
            PackedSequences unitigs = simplitigs_from_strings(t.unitigs);
            RawVector<int64_t> abundances;
            for (size_t i = 0; i < t.unitigs.size(); ++i) abundances.push_back(10 * (i + 1));
            std::stringstream superstring, mask, joins, abundances_out;

            size_t length = BMS(unitigs, t.k, t.complements, superstring, mask, joins, &abundances, &abundances_out);

            EXPECT_EQ(t.wantSuperstring, superstring.str());
            EXPECT_EQ(t.wantMask, mask.str());
            EXPECT_EQ(t.wantJoins, joins.str());
            EXPECT_EQ(t.wantAbundances, abundances_out.str());
            EXPECT_EQ(t.wantSuperstring.size() - 1, length);
        }
    }

    // With several threads, the unitigs and the abundances are read in chunks and the archive is written in batches;
    // for the same joins, the archive has to be the same as the one written by a single thread.
    TEST(BMS, Threads) {
        std::string path = (std::filesystem::temp_directory_path() / "kmercamel_bms_threads_test.fa").string();
        std::mt19937_64 random(8);
        const int k = 9;
        std::vector<std::string> sequences;
        {
            std::ofstream out(path);
            for (int i = 0; i < 50000; ++i) {
                std::string sequence(k + random() % 40, 'A');
                for (char &c : sequence) c = "ACGT"[random() % 4];
                out << ">" << i << " LN:i:" << sequence.size() << " ka:f:" << (i % 1000) << "." << (i % 10) << "\n" << sequence << "\n";
                sequences.push_back(sequence);
            }
        }
        RawVector<int64_t> abundances;
        PackedSequences unitigs;
        {
            ScopedThreads scoped(1);
            unitigs = ReadUnitigs(path, k, &abundances);
        }
        ASSERT_EQ(sequences.size(), unitigs.size());
        for (int threads : {2, 5}) {
            ScopedThreads scoped(threads);
            RawVector<int64_t> got_abundances;
            PackedSequences got = ReadUnitigs(path, k, &got_abundances);
            ASSERT_EQ(unitigs.size(), got.size());
            ASSERT_EQ(abundances.size(), got_abundances.size());
            for (size_t i = 0; i < unitigs.size(); ++i) {
                ASSERT_EQ(sequences[i], got.to_string(i)) << i;
                ASSERT_EQ(abundances[i], got_abundances[i]) << i;
            }
        }
        std::remove(path.c_str());

        SimplitigJoins joins = OverlapHamiltonianPath(unitigs, k, true);
        std::string want[4];
        size_t want_length = 0;
        for (int threads : {1, 2, 3, 8}) {
            ScopedThreads scoped(threads);
            std::stringstream superstring, mask, joins_out, abundances_out;
            size_t length = BMSFromPath(joins, unitigs, k, true, superstring, mask, joins_out, &abundances, &abundances_out);
            std::string got[4] = {superstring.str(), mask.str(), joins_out.str(), abundances_out.str()};
            if (threads == 1) {
                for (int i = 0; i < 4; ++i) want[i] = got[i];
                want_length = length;
                ASSERT_EQ(length + 1, want[0].size());
                continue;
            }
            ASSERT_EQ(want_length, length);
            for (int i = 0; i < 4; ++i) ASSERT_TRUE(want[i] == got[i]) << "component " << i << " with " << threads << " threads";
        }
    }

    /// Decode the unitigs from a BMS archive in a straightforward way (with the given abundances, if not empty).
    std::string DecodeBMSForTest(const std::string &superstring, const std::string &mask, const std::string &joins,
                                 const std::vector<std::string> &abundances, int k) {
        std::string result;
        size_t count = 0;
        size_t start = std::string::npos;
        for (size_t i = 0; i <= mask.size(); ++i) {
            bool one = i < mask.size() && mask[i] == '1';
            if (start != std::string::npos && (!one || joins[i] == '1')) {
                result += superstring.substr(start, i + k - 1 - start) + "\n";
                start = std::string::npos;
            }
            if (one && start == std::string::npos) {
                start = i;
                result += ">" + std::to_string(count) + (abundances.empty() ? "" : " ka:f:" + abundances[count]) + "\n";
                ++count;
            }
        }
        return result;
    }

    std::string BMSToUnitigsForTest(const std::string &superstring, const std::string &mask, const std::string &joins,
                                    const std::string *abundances, int k, size_t block_size = size_t(1) << 20) {
        std::istringstream superstringf(superstring), maskf(mask), joinsf(joins);
        std::istringstream abundancesf(abundances == nullptr ? "" : *abundances);
        std::ostringstream of;
        BMSToUnitigs(superstringf, maskf, joinsf, abundances == nullptr ? nullptr : &abundancesf, k, of, block_size);
        return of.str();
    }

    TEST(BMS, BMSToUnitigs) {
        struct TestCase {
            std::string superstring, mask, joins, abundances;
            int k;
            std::string want;
        };
        std::vector<TestCase> tests = {
                // TAC -> ACG by overlap 2 and ACG -> GGC by overlap 1.
                {"TACGGC\n", "110100\n", "010000\n", "20\n10\n30\n", 3,
                 ">0 ka:f:2.0\nTAC\n>1 ka:f:1.0\nACG\n>2 ka:f:3.0\nGGC\n"},
                {"TACG\n", "1100\n", "0000\n", "10", 3, ">0 ka:f:1.0\nTACG\n"},
                {"AAACCC\n", "100100\n", "000000\n", "36\n\n  -5 \n", 3, ">0 ka:f:3.6\nAAA\n>1 ka:f:-0.5\nCCC\n"},
                // Without the line ends, with the Windows ones, and with other lines behind the first one.
                {"ACGT", "1111", "0101", "1 2\t3", 1,
                 ">0 ka:f:0.1\nA\n>1 ka:f:0.2\nCG\n>2 ka:f:0.3\nT\n"},
                {"ACGT\r\n", "1111\r\n", "0101\r\n", "1\r\n2\r\n3\r\n", 1,
                 ">0 ka:f:0.1\nA\n>1 ka:f:0.2\nCG\n>2 ka:f:0.3\nT\n"},
                {"ACGT\nAAAA\n", "1100\n1111\n", "0000\n1111\n", "123456789012345678\n", 3,
                 ">0 ka:f:12345678901234567.8\nACGT\n"},
                // An empty archive.
                {"\n", "\n", "\n", "", 31, ""},
                // The case of the mask is not checked.
                {"acgt\n", "1100\n", "0000\n", "0\n", 3, ">0 ka:f:0.0\nacgt\n"},
        };
        for (auto &t : tests) {
            for (size_t block_size : {1, 2, 3, 5, 1 << 20}) {
                EXPECT_EQ(t.want, BMSToUnitigsForTest(t.superstring, t.mask, t.joins, &t.abundances, t.k, block_size))
                    << t.superstring << " " << block_size;
            }
        }
        // Without abundances.
        EXPECT_EQ(">0\nTAC\n>1\nACG\n>2\nGGC\n", BMSToUnitigsForTest("TACGGC\n", "110100\n", "010000\n", nullptr, 3));
    }

    TEST(BMS, BMSToUnitigsRandom) {
        std::mt19937 generator(42);
        for (int test = 0; test < 2000; ++test) {
            int k = 1 + generator() % 12;
            size_t length = generator() % 120;
            // Mostly ones in the mask to get also long unitigs; the archive is not valid in general.
            int ones = generator() % 11;
            std::string superstring, mask, joins;
            for (size_t i = 0; i < length; ++i) {
                superstring += "ACGT"[generator() % 4];
                mask += (int)(generator() % 10) < ones ? '1' : '0';
                joins += generator() % 4 == 0 ? '1' : '0';
            }
            std::vector<std::string> abundances;
            std::string abundances_text;
            for (size_t i = 0; i < length; ++i) {
                int64_t abundance = generator() % 100000;
                abundances_text += std::to_string(abundance) + "\n";
            }
            std::string decoded = DecodeBMSForTest(superstring, mask, joins, abundances, k);
            size_t unitigs = std::count(decoded.begin(), decoded.end(), '>');
            std::istringstream numbers(abundances_text);
            std::string line;
            abundances_text.clear();
            for (size_t i = 0; i < unitigs && std::getline(numbers, line); ++i) {
                int64_t value = std::stoll(line);
                abundances.push_back(std::to_string(value / 10) + "." + std::to_string(value % 10));
                abundances_text += line + "\n";
            }
            std::string want = DecodeBMSForTest(superstring, mask, joins, abundances, k);
            for (size_t block_size : {(size_t)1 + generator() % 4, (size_t)5 + generator() % 30, size_t(1) << 20}) {
                ASSERT_EQ(want, BMSToUnitigsForTest(superstring + "\n", mask + "\n", joins + "\n", &abundances_text, k, block_size))
                    << "k=" << k << " superstring=" << superstring << " mask=" << mask << " joins=" << joins << " block=" << block_size;
                ASSERT_EQ(DecodeBMSForTest(superstring, mask, joins, {}, k),
                          BMSToUnitigsForTest(superstring, mask, joins, nullptr, k, block_size));
            }
        }
    }

    TEST(BMS, BMSToUnitigsRoundTrip) {
        // Decoding the BMS archive of unitigs gives the unitigs (in the order of the superstring).
        std::mt19937 generator(7);
        for (int test = 0; test < 200; ++test) {
            int k = 2 + generator() % 6;
            bool complements = generator() % 2;
            std::vector<std::string> input;
            // Simplitigs of random k-mers suffice, as only distinct k-mers are needed.
            std::set<std::string> seen;
            size_t count = 1 + generator() % 40;
            for (size_t i = 0; i < count; ++i) {
                std::string kmer;
                for (int j = 0; j < k; ++j) kmer += "ACGT"[generator() % 4];
                std::string reverse = kmer;
                std::reverse(reverse.begin(), reverse.end());
                for (char &c : reverse) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
                if (seen.count(kmer) || (complements && seen.count(reverse))) continue;
                seen.insert(kmer);
                input.push_back(kmer);
            }
            PackedSequences unitigs = simplitigs_from_strings(input);
            RawVector<int64_t> abundances;
            for (size_t i = 0; i < input.size(); ++i) abundances.push_back(10 * (int64_t)i);
            std::stringstream superstring, mask, joins, abundances_out;
            BMS(unitigs, k, complements, superstring, mask, joins, &abundances, &abundances_out);
            std::ostringstream decoded;
            size_t decoded_count = BMSToUnitigs(superstring, mask, joins, &abundances_out, k, decoded, 3);
            ASSERT_EQ(input.size(), decoded_count);
            std::istringstream lines(decoded.str());
            std::string header, sequence;
            std::set<size_t> indices;
            for (size_t i = 0; i < decoded_count; ++i) {
                ASSERT_TRUE(std::getline(lines, header) && std::getline(lines, sequence));
                // The abundance is the index of the unitig in the input.
                std::string prefix = ">" + std::to_string(i) + " ka:f:";
                ASSERT_EQ(prefix, header.substr(0, prefix.size()));
                size_t index = std::stoul(header.substr(prefix.size()));
                ASSERT_EQ(header.substr(header.size() - 2), ".0");
                ASSERT_LT(index, input.size());
                indices.insert(index);
                if (sequence != input[index]) {
                    std::string reverse = sequence;
                    std::reverse(reverse.begin(), reverse.end());
                    for (char &c : reverse) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
                    ASSERT_TRUE(complements);
                    ASSERT_EQ(input[index], reverse);
                }
            }
            ASSERT_EQ(input.size(), indices.size());
        }
    }

    // The memory-efficient variant reads the same unitigs and abundances, and the decoded archive contains each unitig
    // with its abundance. (That the superstring is a greedy one is tested in global_compact_unittest.h.)
    TEST(BMS, MemoryEfficient) {
        std::string path = (std::filesystem::temp_directory_path() / "kmercamel_bms_memory_efficient_test.fa").string();
        std::mt19937_64 random(21);
        for (int test = 0; test < 60; ++test) {
            const int k = std::vector<int>{1, 2, 5, 9, 31, 33, 64, 127}[random() % 8];
            const bool complements = random() % 2;
            const size_t count = test % 10 == 0 ? 10000 : 1 + random() % 300;
            {
                std::ofstream out(path);
                for (size_t i = 0; i < count; ++i) {
                    std::string sequence(k + random() % 30, 'A');
                    for (char &c : sequence) c = "ACGT"[random() % 4];
                    out << ">" << i << " ka:f:" << (random() % 20 == 0 ? random() % 1000000 : random() % 10) << "." << (random() % 10) << "\n" << sequence << "\n";
                }
            }
            RawVector<int64_t> abundances;
            const PackedSequences unitigs = ReadUnitigs(path, k, &abundances);
            CompactIntegers compact_abundances;
            const CompactSequences compact = ReadUnitigs(path, k, &compact_abundances);
            ASSERT_EQ(count, compact.size());
            ASSERT_EQ(count, compact_abundances.size());
            std::multiset<std::pair<std::string, std::string>> want, got;
            auto normalize = [&](std::string unitig) {
                std::string reverse(unitig.rbegin(), unitig.rend());
                for (char &c : reverse) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
                return complements ? std::min(unitig, reverse) : unitig;
            };
            for (size_t i = 0; i < count; ++i) {
                ASSERT_EQ(unitigs.to_string(i), compact.to_string(i));
                ASSERT_EQ(abundances[i], (int64_t)compact_abundances[i]);
                want.emplace(normalize(unitigs.to_string(i)), std::to_string(abundances[i] / 10) + "." + std::to_string(abundances[i] % 10));
            }
            std::stringstream superstring, mask, joins, abundances_out;
            const size_t length = BMS(compact, k, complements, superstring, mask, joins, &compact_abundances, &abundances_out);
            ASSERT_EQ(length + 1, superstring.str().size());
            std::ostringstream decoded;
            ASSERT_EQ(count, BMSToUnitigs(superstring, mask, joins, &abundances_out, k, decoded));
            std::istringstream lines(decoded.str());
            std::string header, sequence;
            while (std::getline(lines, header) && std::getline(lines, sequence)) {
                got.emplace(normalize(sequence), header.substr(header.find("ka:f:") + 5));
            }
            ASSERT_TRUE(want == got) << "k=" << k << " complements=" << complements << " count=" << count;

            // The masked superstring is the same, only in a different format.
            std::stringstream masked;
            ASSERT_EQ(length, GlobalCompact(compact, masked, k, complements));
            const std::string superstring_text = superstring.str(), mask_text = mask.str(), masked_text = masked.str();
            ASSERT_EQ(length, masked_text.size());
            for (size_t i = 0; i < length; ++i) {
                ASSERT_EQ(superstring_text[i], toupper(masked_text[i]));
                ASSERT_EQ(mask_text[i] == '1', (bool)isupper(masked_text[i]));
            }
        }
        {
            std::ofstream out(path);
            out << ">0 ka:f:-1.0\nACGT\n";
        }
        CompactIntegers abundances;
        EXPECT_THROW(ReadUnitigs(path, 3, &abundances), std::invalid_argument);
        std::remove(path.c_str());
    }

    TEST(BMS, BMSToUnitigsErrors) {
        std::string abundances = "1\n2\n";
        // Different lengths.
        EXPECT_THROW(BMSToUnitigsForTest("ACG\n", "1000\n", "0000\n", nullptr, 3), std::invalid_argument);
        EXPECT_THROW(BMSToUnitigsForTest("ACGTA\n", "1000\n", "0000\n", nullptr, 3), std::invalid_argument);
        EXPECT_THROW(BMSToUnitigsForTest("ACGT\n", "1000\n", "000\n", nullptr, 3), std::invalid_argument);
        EXPECT_THROW(BMSToUnitigsForTest("ACGT\n", "1000\n", "00000\n", nullptr, 3), std::invalid_argument);
        EXPECT_THROW(BMSToUnitigsForTest("ACGT\n", "100\n", "0000\n", nullptr, 3), std::invalid_argument);
        // The number of abundances is not the number of unitigs.
        EXPECT_NO_THROW(BMSToUnitigsForTest("AAACCC\n", "100100\n", "000000\n", &abundances, 3));
        EXPECT_THROW(BMSToUnitigsForTest("AAAC\n", "1000\n", "0000\n", &abundances, 3), std::invalid_argument);
        EXPECT_THROW(BMSToUnitigsForTest("AAACCCGGG\n", "100100100\n", "000000000\n", &abundances, 3), std::invalid_argument);
        // Invalid abundances.
        for (std::string invalid : {"1.5\n", "x\n", "-\n", "1x\n", "1234567890123456789\n"}) {
            EXPECT_THROW(BMSToUnitigsForTest("AAAC\n", "1000\n", "0000\n", &invalid, 3), std::invalid_argument) << invalid;
        }
    }
}
