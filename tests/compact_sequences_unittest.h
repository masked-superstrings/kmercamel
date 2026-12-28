#pragma once
#include "../src/compact_sequences.h"

#include <random>
#include <string>
#include <vector>

#include "kmer_types.h"

#include "gtest/gtest.h"

namespace {
    TEST(CompactSequences, MappedArray) {
        MappedArray<uint64_t> array(1000), empty;
        EXPECT_EQ(1000u, array.size());
        for (size_t i = 0; i < array.size(); ++i) ASSERT_EQ(0u, array[i]);
        array[999] = 5;
        MappedArray<uint64_t> moved(std::move(array));
        EXPECT_EQ(0u, array.size());
        EXPECT_EQ(5u, moved[999]);
        empty = std::move(moved);
        EXPECT_EQ(5u, empty[999]);
        empty.release();
        EXPECT_EQ(0u, empty.size());
    }

    TEST(CompactSequences, PackedIntegers) {
        std::mt19937_64 random(1);
        for (unsigned width = 1; width <= 64; ++width) {
            const size_t size = 1 + random() % 300;
            const uint64_t mask = width == 64 ? ~uint64_t(0) : (uint64_t(1) << width) - 1;
            PackedIntegers integers(size, width);
            std::vector<uint64_t> want(size, 0);
            ASSERT_EQ(size, integers.size());
            for (size_t i = 0; i < size; ++i) ASSERT_EQ(0u, integers.get(i));
            // Rewriting an integer does not change the others.
            for (int step = 0; step < 1000; ++step) {
                const size_t index = random() % size;
                want[index] = step % 5 == 0 ? mask : step % 5 == 1 ? 0 : random() & mask;
                integers.set(index, want[index]);
                const size_t other = random() % size;
                ASSERT_EQ(want[index], integers.get(index)) << "width " << width;
                ASSERT_EQ(want[other], integers.get(other)) << "width " << width;
            }
            for (size_t i = 0; i < size; ++i) ASSERT_EQ(want[i], integers.get(i)) << "width " << width;
        }
    }

    TEST(CompactSequences, CompactIntegers) {
        std::mt19937_64 random(2);
        for (size_t size : {0, 1, 2, 63, 64, 65, 127, 128, 4095, 4096, 4097, 4160, 8192, 20000}) {
            for (int kind = 0; kind < 8; ++kind) {
                CompactIntegers integers;
                std::vector<uint64_t> want;
                for (size_t i = 0; i < size; ++i) {
                    uint64_t value = 0;
                    if (kind == 1) value = random() % 2;
                    else if (kind == 2) value = random() % 100;
                    else if (kind == 3) value = random() >> (random() % 40 + 20);  // Various magnitudes.
                    else if (kind == 4) value = i % 1000 == 500 ? uint64_t(1) << 40 : 0;  // Mostly zeros.
                    else if (kind == 5) value = i == size / 2 ? uint64_t(1) << 62 : random() % 3;
                    else if (kind == 6) value = i / 4096 % 2 ? random() % 4 : random() % (uint64_t(1) << 30);  // Different segments.
                    else if (kind == 7) value = 1;
                    want.push_back(value);
                    integers.push_back(value);
                }
                integers.finish();
                ASSERT_EQ(size, integers.size());
                uint64_t sum = 0;
                for (size_t i = 0; i < size; ++i) {
                    const CompactIntegers::Item item = integers.get(i);
                    ASSERT_EQ(want[i], item.value) << "size " << size << " kind " << kind << " index " << i;
                    ASSERT_EQ(sum, item.before) << "size " << size << " kind " << kind << " index " << i;
                    ASSERT_EQ(want[i], integers[i]);
                    sum += want[i];
                }
                ASSERT_EQ(sum, integers.sum());
                ASSERT_EQ((size + 63) / 64, integers.blocks());
                sum = 0;
                size_t index = 0;
                for (size_t block = 0; block < integers.blocks(); ++block) {
                    uint64_t sums[CompactIntegers::BLOCK + 1];
                    const size_t count = integers.block_sums(block, sums);
                    ASSERT_EQ(std::min<size_t>(64, size - 64 * block), count);
                    for (size_t i = 0; i < count; ++i) {
                        ASSERT_EQ(sum, sums[i]) << "size " << size << " kind " << kind << " block " << block << " index " << i;
                        sum += want[index++];
                    }
                    ASSERT_EQ(sum, sums[count]) << "size " << size << " kind " << kind << " block " << block;
                }
                ASSERT_EQ(size, index);
            }
        }
        CompactIntegers integers;
        integers.push_back(CompactIntegers::MAX_SUM - 10);
        integers.push_back(9);
        EXPECT_THROW(integers.push_back(1), std::overflow_error);
        integers.finish();
        EXPECT_EQ(CompactIntegers::MAX_SUM - 10, integers[0]);
        EXPECT_EQ(9u, integers[1]);
    }

    TEST(CompactSequences, CompactSequences) {
        std::mt19937_64 random(3);
        for (int iteration = 0; iteration < 200; ++iteration) {
            const size_t min_length = random() % 40, count = iteration == 0 ? 0 : 1 + random() % (iteration % 10 == 0 ? 5000 : 100);
            // The nucleotides are split into blocks of various sizes, also with a single word.
            CompactSequences sequences(min_length, random() % 6);
            std::vector<std::string> want;
            while (want.size() < count) {
                std::string sequence(min_length + random() % (iteration % 3 == 0 ? 3 : 150), 'A');
                for (char &c : sequence) c = "ACGTacgt"[random() % (iteration % 2 ? 8 : 4)];
                if (random() % 10 == 0 && !sequence.empty()) {
                    // A sequence with an invalid character is not appended.
                    std::string invalid = sequence;
                    invalid[random() % invalid.size()] = "N-\n "[random() % 4];
                    ASSERT_FALSE(sequences.append(invalid));
                }
                ASSERT_TRUE(sequences.append(sequence));
                for (char &c : sequence) c = toupper(c);
                want.push_back(sequence);
            }
            sequences.finish();
            ASSERT_EQ(want.size(), sequences.size());
            ASSERT_EQ(want.empty(), sequences.empty());
            uint64_t offset = 0;
            size_t index = 0;
            for (size_t block = 0; block < sequences.blocks(); ++block) {
                uint64_t offsets[CompactSequences::BLOCK + 1];
                const size_t in_block = sequences.block_offsets(block, offsets);
                for (size_t i = 0; i < in_block; ++i, ++index) {
                    ASSERT_EQ(offset, offsets[i]);
                    const SequencePlace place = sequences.place(index);
                    ASSERT_EQ(offset, place.offset);
                    ASSERT_EQ(offset, sequences.offset(index));
                    ASSERT_EQ(want[index].size(), place.length);
                    ASSERT_EQ(want[index].size(), sequences.length(index));
                    ASSERT_EQ(want[index], sequences.to_string(index));
                    std::string reverse_complement(want[index].rbegin(), want[index].rend());
                    for (char &c : reverse_complement) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
                    ASSERT_EQ(reverse_complement, sequences.to_string(index, true));
                    offset += place.length;
                }
                ASSERT_EQ(offset, offsets[in_block]);
            }
            ASSERT_EQ(want.size(), index);
            ASSERT_EQ(offset, sequences.total_length());
        }
        CompactSequences sequences(4);
        EXPECT_THROW(sequences.append("ACG"), std::invalid_argument);
    }
}
