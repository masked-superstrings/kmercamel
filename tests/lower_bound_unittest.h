#pragma once

#include "kmer_types.h"

#include "../src/lower_bound.h"
#include "../src/simplitigs.h"

#include "gtest/gtest.h"

namespace {
    TEST(LowerBound, LowerBoundLength) {
        struct TestCase {
            std::vector<std::string> kMers;
            int k;
            bool complements;
            size_t wantResult;
        };
        std::vector<TestCase> tests = {
                {
                        {"ACG", "CGT", "TAA"},
                        3, false, 5
                },
                {
                        {"ACGT", "TAA"},
                        3, false, 5
                },
                {
                        {"AC", "GG"},
                        2, true, 3
                },
                {
                        {"AAACCC", "CCCAAA", "TGGGGT"},
                        6, false, 11
                },
        };

        for (auto &t : tests) {
            auto gotResult = LowerBoundLength(simplitigs_from_strings(t.kMers), t.k, t.complements);

            ASSERT_EQ(t.wantResult, gotResult);
        }
    }

    TEST(LowerBound, LowerBoundLengthSparseMatchesDenseForSingletonSimplitigs) {
        PackedSequences simplitigs = simplitigs_from_strings({"ACG", "CGT", "TAA"});
        constexpr int k = 3;
        auto kMerVec = simplitigs_to_kmer_vec(kmer_t(0), simplitigs, k, 16);
        size_t sparse = LowerBoundLengthSparse(wrapper, kMerVec, k, false);
        size_t dense = LowerBoundLength(simplitigs, k, false);
        ASSERT_EQ(dense, sparse);
    }
}
