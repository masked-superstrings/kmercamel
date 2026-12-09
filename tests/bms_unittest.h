#pragma once
#include "../src/bms.h"

#include "kmer_types.h"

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
}
