#include "threads_unittest.h"
#include "kmers_unittest.h"
#include "parser_unittest.h"
#include "sequences_unittest.h"
#include "compact_sequences_unittest.h"
#include "fasta_reader_unittest.h"
#include "global_unittest.h"
#include "global_compact_unittest.h"
#include "global_sparse_unittest.h"
#include "global_ac_unittest.h"
#include "local_unittest.h"
#include "local_ac_unittest.h"
#include "streaming_unittest.h"
#include "ac_automaton_unittest.h"
#include "lower_bound_unittest.h"
#include "masks_unittest.h"
#include "conversions_unittest.h"
#include "simplitigs_unittest.h"
#include "bms_unittest.h"
#include "kmer_set_unittest.h"

#include "gtest/gtest.h"

int main(int argc, char **argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
