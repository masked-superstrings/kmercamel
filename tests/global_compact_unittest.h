#pragma once
#include "../src/global_compact.h"

#include <algorithm>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "kmer_types.h"
#include "greedy_verifier.h"
#include "global_unittest.h"

#include "gtest/gtest.h"

namespace {
    /// Sets the parameters of the memory-efficient variant of the greedy algorithm so that small inputs are processed
    /// in the same ways as the large ones; restores the original parameters at the end.
    struct ScopedCompactGreedyParameters {
        greedy_detail::CompactGreedyParameters saved = greedy_detail::CompactGreedyParams();
        ScopedCompactGreedyParameters(size_t buffer_bytes, unsigned min_end_bits, unsigned low_end_bits, unsigned max_hash_bits) {
            greedy_detail::CompactGreedyParameters &parameters = greedy_detail::CompactGreedyParams();
            parameters.min_buffer_bytes = buffer_bytes;
            parameters.buffer_bytes_per_simplitig = 0;
            parameters.min_end_bits = min_end_bits;
            parameters.low_end_bits = low_end_bits;
            parameters.max_hash_bits = max_hash_bits;
        }
        ~ScopedCompactGreedyParameters() { greedy_detail::CompactGreedyParams() = saved; }
    };

    CompactSequences CompactFromStrings(const std::vector<std::string> &strings, int k) {
        CompactSequences sequences(k, 3);
        for (const std::string &s : strings) EXPECT_TRUE(sequences.append(s));
        sequences.finish();
        return sequences;
    }

    /// Check the path found by the memory-efficient variant: it has to visit each simplitig once, the joins have to be
    /// those of the joiner, and the joins with the reported overlaps have to be a result of the greedy algorithm
    /// according to the independent verifier. Return a description of a problem or an empty string.
    std::string VerifyCompactPath(const std::vector<std::string> &strings, int k, bool complements,
                                  const greedy_detail::CompactGreedyJoiner &joiner) {
        const size_t n = strings.size();
        std::vector<size_t> partner(2 * n, greedy_verifier::NO_PARTNER);
        std::vector<int> overlap(2 * n, -1);
        std::vector<bool> visited(n, false);
        std::string problem;
        size_t count = 0, previous_exit = 0;
        int expected_overlap = -1;
        uint64_t offset_sum = 0;
        // (The verifier uses the numbers i and i + n for the ends, and the joiner uses 2i and 2i + 1.)
        auto joiner_end = [n](size_t end) { return end < n ? 2 * end : 2 * (end - n) + 1; };
        joiner.ForEachOnPath([&](size_t index, const SequencePlace &place, bool reversed, int previous_overlap, int next_overlap) {
            if (index >= n || visited[index]) {
                problem = "a simplitig visited twice";
                return;
            }
            visited[index] = true;
            if (place.length != strings[index].size()) problem = "wrong length of a simplitig";
            offset_sum += place.length;
            if (!complements && reversed) problem = "a reversed simplitig in the unidirectional model";
            if (previous_overlap != expected_overlap) problem = "different overlaps of two consecutive simplitigs";
            const size_t entry = reversed ? index + n : index, exit = reversed ? index : index + n;
            if (count > 0) {
                partner[entry] = previous_exit;
                partner[previous_exit] = entry;
                overlap[entry] = overlap[previous_exit] = previous_overlap;
                if (joiner.is_free(joiner_end(entry)) || joiner.partner(joiner_end(entry)) != joiner_end(previous_exit)) {
                    problem = "the path differs from the joins";
                }
            } else if (!joiner.is_free(joiner_end(entry))) {
                problem = "the path starts in an end which is not free";
            }
            previous_exit = exit;
            expected_overlap = next_overlap;
            ++count;
        });
        if (!problem.empty()) return problem;
        if (count != n) return "the path does not visit all simplitigs";
        if (expected_overlap != -1) return "the last simplitig has an overlap with the next one";
        if (!joiner.is_free(joiner_end(previous_exit))) return "the path ends in an end which is not free";
        problem = greedy_verifier::VerifyStrings<greedy_verifier::StringKeys>(strings, k, complements, false, partner, overlap);
        if (problem.empty() && k <= 33) {
            problem = greedy_verifier::VerifyStrings<greedy_verifier::IntegerKeys>(strings, k, complements, false, partner, overlap);
        }
        return problem;
    }

    /// Return a description of a problem unless the masked superstring represents exactly the k-mers of the simplitigs,
    /// each as many times as it occurs there.
    std::string VerifyRepresentedKmers(const std::vector<std::string> &strings, const std::string &superstring, int k, bool complements) {
        auto canonical = [&](const std::string &kmer) { return complements ? std::min(kmer, GlobalTestReverseComplement(kmer)) : kmer; };
        std::string upper = superstring;
        for (char &c : upper) c = toupper(c);
        std::multiset<std::string> want, got;
        for (auto &s : strings) for (size_t i = 0; i + k <= s.size(); ++i) want.insert(canonical(s.substr(i, k)));
        for (size_t i = 0; i < superstring.size(); ++i) {
            if (!isupper(superstring[i])) continue;
            if (i + k > superstring.size()) return "a one in the mask at the end";
            got.insert(canonical(upper.substr(i, k)));
        }
        return want == got ? "" : "different k-mers";
    }

    TEST(GlobalCompact, SmallInputs) {
        struct TestCase {
            std::vector<std::string> input;
            int k;
            bool complements;
            std::string wantResult;
        };
        std::vector<TestCase> tests = {
                {{"CGT", "TAC", "ACG"}, 3, false, "TACgt"},
                {{"ACGT"}, 1, false, "ACGT"},
                {{"A"}, 1, true, "A"},
                {{"TACT", "ACTT"}, 4, false, "TActt"},
                {{"ACGT", "TTT"}, 3, false, "ACgTtt"},
                {{"TTTCTTTTTTTTTTTTTTTTTTTTTTTTTTG", "TTCTTTTTTTTTTTTTTTTTTTTTTTTTTGA"}, 31, false, "TTtcttttttttttttttttttttttttttga"},
                {{"GCC", "TTGG"}, 3, true, "GCCaa"},
        };
        for (auto &t : tests) {
            std::stringstream of;
            size_t length = GlobalCompact(CompactFromStrings(t.input, t.k), of, t.k, t.complements);
            EXPECT_EQ(t.wantResult, of.str());
            EXPECT_EQ(t.wantResult.size(), length);
        }
    }

    TEST(GlobalCompact, InvalidInput) {
        EXPECT_THROW(greedy_detail::CompactGreedyJoiner(CompactFromStrings({"ACGT"}, 4), 0, true), std::invalid_argument);
        EXPECT_THROW(greedy_detail::CompactGreedyJoiner(CompactFromStrings({std::string(200, 'A')}, 128), 128, true), std::invalid_argument);
        EXPECT_THROW(greedy_detail::CompactGreedyJoiner(CompactFromStrings({}, 4), 4, true), std::invalid_argument);
    }

    // The joins for random inputs are checked by the independent verifier. The working space is mostly much smaller than
    // what is needed for all ends, so that there are several ranges of hashes and also too many ends with the same
    // string; the numbers of the ends are stored as if there were more than 2^32 of them, also with nonzero values of
    // the bits which are stored separately from the 32 lowest ones; and different strings may have the same hash.
    TEST(GlobalCompact, Random) {
        std::mt19937_64 random(2025);
        const std::vector<int> ks = {1, 2, 3, 4, 5, 8, 12, 16, 17, 28, 29, 30, 31, 32, 33, 34, 35, 47, 63, 64, 65, 66, 67, 96, 97, 98, 99, 126, 127};
        for (int iteration = 0; iteration < 600; ++iteration) {
            const int k = iteration < 5 * (int)ks.size() ? ks[iteration % ks.size()] : 2 + random() % 14;
            const size_t n = iteration % 7 == 0 ? 1 + random() % 4 : 1 + random() % 120;
            const std::vector<std::string> strings = RandomSimplitigs(random, k, n, iteration % 6 % 5);
            const CompactSequences simplitigs = CompactFromStrings(strings, k);
            for (int variant = 0; variant < 6; ++variant) {
                const bool complements = variant % 2 == 0;
                const size_t buffer_bytes = variant < 2 ? size_t(1) << 16 : random() % 4 == 0 ? 0 : random() % 600;
                const unsigned min_end_bits = std::vector<unsigned>{1, 33, 34, 40}[random() % 4];
                const unsigned low_end_bits = std::vector<unsigned>{32, 32, 5, 1, 0}[random() % 5];
                const unsigned max_hash_bits = std::vector<unsigned>{64, 64, 40, 4, 1}[random() % 5];
                ScopedCompactGreedyParameters parameters(buffer_bytes, min_end_bits, low_end_bits, max_hash_bits);
                greedy_detail::CompactGreedyJoiner joiner(simplitigs, k, complements);
                joiner.Compute();
                ASSERT_EQ("", VerifyCompactPath(strings, k, complements, joiner))
                        << "k=" << k << " n=" << strings.size() << " iteration=" << iteration << " complements=" << complements
                        << " buffer=" << buffer_bytes << " end bits=" << min_end_bits << " low end bits=" << low_end_bits
                        << " hash bits=" << max_hash_bits;
                if (variant > 1) continue;
                std::stringstream of;
                const size_t length = GlobalCompact(simplitigs, of, k, complements);
                ASSERT_EQ(of.str().size(), length);
                ASSERT_EQ("", VerifyRepresentedKmers(strings, of.str(), k, complements)) << "k=" << k << " iteration=" << iteration;
            }
        }
    }

    // Larger inputs of all kinds with the default parameters and with a small working space.
    TEST(GlobalCompact, Large) {
        std::mt19937_64 random(12);
        for (int round = 0; round < 10; ++round) {
            const int k = std::vector<int>{9, 21, 31, 40, 5, 33}[round % 6];
            const int kind = std::vector<int>{1, 4, 2, 0, 3}[round % 5];
            const std::vector<std::string> strings = RandomSimplitigs(random, k, 10000, kind);
            const CompactSequences simplitigs = CompactFromStrings(strings, k);
            for (bool complements : {true, false}) {
                for (size_t buffer_bytes : {size_t(1) << 24, size_t(1) << 14}) {
                    ScopedCompactGreedyParameters parameters(buffer_bytes, round % 2 ? 34 : 1, round % 4 < 2 ? 12 : 32, round % 3 == 2 ? 10 : 64);
                    greedy_detail::CompactGreedyJoiner joiner(simplitigs, k, complements);
                    joiner.Compute();
                    ASSERT_EQ("", VerifyCompactPath(strings, k, complements, joiner))
                            << "k=" << k << " round=" << round << " complements=" << complements << " buffer=" << buffer_bytes;
                }
            }
        }
    }
}
