#pragma once
#include "../src/sequences.h"

#include <random>
#include <string>
#include <vector>

#include "kmer_types.h"

#include "gtest/gtest.h"

namespace {
    std::string TestReverseComplement(const std::string &sequence) {
        std::string result(sequence.rbegin(), sequence.rend());
        for (char &c : result) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
        return result;
    }

    TEST(Sequences, AppendAndDecode) {
        PackedSequences sequences;
        EXPECT_TRUE(sequences.empty());
        std::vector<std::string> strings = {"A", "ACGT", "", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT",
                                            "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTG"};
        for (auto &s : strings) EXPECT_TRUE(sequences.append(s));
        ASSERT_EQ(strings.size(), sequences.size());
        uint64_t offset = 0;
        for (size_t i = 0; i < strings.size(); ++i) {
            EXPECT_EQ(offset, sequences.offset(i));
            EXPECT_EQ(strings[i].size(), sequences.length(i));
            EXPECT_EQ(strings[i], sequences.to_string(i));
            EXPECT_EQ(TestReverseComplement(strings[i]), sequences.to_string(i, true));
            offset += strings[i].size();
        }
        EXPECT_EQ(offset, sequences.total_length());
    }

    TEST(Sequences, AppendSequences) {
        std::mt19937_64 random(5);
        for (int iteration = 0; iteration < 300; ++iteration) {
            // Collections of sequences of various lengths (also none and empty ones) appended one after another.
            PackedSequences all;
            std::vector<std::string> strings;
            const int collections = 1 + random() % 6;
            for (int c = 0; c < collections; ++c) {
                PackedSequences part;
                const int count = random() % 5;
                for (int i = 0; i < count; ++i) {
                    std::string sequence(random() % (iteration % 3 == 0 ? 5 : 150), 'A');
                    for (char &ch : sequence) ch = "ACGT"[random() % 4];
                    ASSERT_TRUE(part.append(sequence));
                    strings.push_back(sequence);
                }
                all.append(part);
            }
            ASSERT_EQ(strings.size(), all.size());
            uint64_t offset = 0;
            for (size_t i = 0; i < strings.size(); ++i) {
                ASSERT_EQ(offset, all.offset(i));
                ASSERT_EQ(strings[i], all.to_string(i)) << "iteration " << iteration << " sequence " << i;
                offset += strings[i].size();
            }
            ASSERT_EQ(offset, all.total_length());
            // Further sequences can be appended as usual.
            ASSERT_TRUE(all.append("ACGTTGCA"));
            ASSERT_EQ("ACGTTGCA", all.to_string(strings.size()));
            all.shrink_to_fit();
            for (size_t i = 0; i < strings.size(); ++i) ASSERT_EQ(strings[i], all.to_string(i));
        }
    }

    TEST(Sequences, LowerCaseAndInvalidCharacters) {
        PackedSequences sequences;
        EXPECT_TRUE(sequences.append("acgtAcGt"));
        EXPECT_EQ("ACGTACGT", sequences.to_string(0));
        // An invalid sequence is not appended and the following ones are not affected.
        const std::vector<std::string> invalid_sequences = {
                "ACGNT", "N", "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC-", "ACG T", "ACGU", std::string("AC\0GT", 5)};
        for (const std::string &invalid : invalid_sequences) {
            EXPECT_FALSE(sequences.append(invalid)) << invalid;
            EXPECT_EQ(1u, sequences.size());
            EXPECT_EQ(8u, sequences.total_length());
        }
        EXPECT_TRUE(sequences.append("TTGCA"));
        EXPECT_EQ("ACGTACGT", sequences.to_string(0));
        EXPECT_EQ("TTGCA", sequences.to_string(1));
    }

    TEST(Sequences, Random) {
        std::mt19937_64 random(7);
        PackedSequences sequences;
        std::vector<std::string> strings;
        for (int i = 0; i < 2000; ++i) {
            size_t length = i < 200 ? i : random() % 400;
            std::string s(length, 'A');
            for (char &c : s) c = letters[random() % 4];
            if (i % 3 == 0) {
                std::vector<uint8_t> codes(length);
                for (size_t j = 0; j < length; ++j) codes[j] = nucleotideToInt[(uint8_t)s[j]];
                sequences.append_codes(codes.data(), length);
            } else {
                ASSERT_TRUE(sequences.append(s));
            }
            strings.push_back(s);
        }
        sequences.shrink_to_fit();
        ASSERT_EQ(strings.size(), sequences.size());
        for (size_t i = 0; i < strings.size(); ++i) {
            const std::string &s = strings[i];
            ASSERT_EQ(s, sequences.to_string(i));
            ASSERT_EQ(TestReverseComplement(s), sequences.to_string(i, true));
            for (int repetition = 0; repetition < 4 && !s.empty(); ++repetition) {
                size_t position = random() % s.size();
                size_t length = std::min<size_t>(1 + random() % 32, s.size() - position);
                uint64_t expected = 0;
                for (size_t j = 0; j < length; ++j) expected = (expected << 2) | nucleotideToInt[(uint8_t)s[position + j]];
                ASSERT_EQ(expected, sequences.get64(sequences.offset(i) + position, length));
                ASSERT_EQ(s[position], letters[sequences.at(sequences.offset(i) + position)]);
                // A part of the sequence in both orientations.
                size_t part = random() % (s.size() - position + 1);
                std::string decoded(part, '?');
                sequences.decode(sequences.offset(i) + position, part, &decoded[0]);
                ASSERT_EQ(s.substr(position, part), decoded);
                sequences.decode_reverse_complement(sequences.offset(i) + position, part, &decoded[0]);
                ASSERT_EQ(TestReverseComplement(s.substr(position, part)), decoded);
            }
        }
    }

    TEST(Sequences, KMer) {
        PackedSequences sequences;
        sequences.append("T");
        std::string s;
        for (int i = 0; i < 300; ++i) s += letters[(i * 7 + i / 3) % 4];
        sequences.append(s);
#ifdef EXTRA_LARGE_KMERS
        std::vector<int> ks = {1, 31, 32, 33, 63, 64, 65, 96, 97, 127};
#else
    #ifdef LARGE_KMERS
        std::vector<int> ks = {1, 31, 32, 33, 63};
    #else
        std::vector<int> ks = {1, 2, 16, 31};
    #endif
#endif
        for (int k : ks) {
            for (size_t position : {size_t(0), size_t(5), size_t(31), size_t(32), size_t(100), s.size() - k}) {
                kmer_t expected = 0;
                for (int j = 0; j < k; ++j) expected = (expected << 2) | kmer_t(nucleotideToInt[(uint8_t)s[position + j]]);
                EXPECT_TRUE(expected == sequences.kmer<kmer_t>(sequences.offset(1) + position, k)) << k << " " << position;
            }
        }
    }
}
