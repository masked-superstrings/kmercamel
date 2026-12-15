#pragma once
#include "../src/fasta_reader.h"
#include "../src/parser.h"

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <tuple>
#include <vector>

#include "gtest/gtest.h"

namespace {
    typedef std::tuple<std::string, std::string, std::string> TestRecord;

    /// Read all records of the given content using a buffer of the given size.
    std::vector<TestRecord> ReadAllRecords(const std::string &content, size_t buffer_size, bool gzipped = false) {
        std::string path = (std::filesystem::temp_directory_path() / "kmercamel_fasta_reader_test").string() + (gzipped ? ".gz" : ".fa");
        if (gzipped) {
            gzFile out = gzopen(path.c_str(), "wb");
            gzwrite(out, content.data(), content.size());
            gzclose(out);
        } else {
            std::ofstream out(path, std::ios::binary);
            out << content;
        }
        gzFile fp = OpenFile(path);
        std::vector<TestRecord> records;
        {
            FastaReader reader(fp, buffer_size);
            FastaReader::Record record;
            while (reader.next(record)) {
                records.emplace_back(std::string(record.name, record.name_length), std::string(record.comment, record.comment_length),
                                     std::string(record.sequence, record.length));
            }
        }
        gzclose(fp);
        std::remove(path.c_str());
        return records;
    }

    TEST(FastaReader, Formats) {
        struct TestCase {
            std::string content;
            std::vector<TestRecord> want;
        };
        std::vector<TestCase> tests = {
                {"", {}},
                {"no header\n", {}},
                {">a\nACGT\n", {TestRecord{"a", "", "ACGT"}}},
                // No new line at the end, comments, and empty sequences.
                {">a b c\nACGT\n>b\n>c  x\nAC", {TestRecord{"a", "b c", "ACGT"}, TestRecord{"b", "", ""}, TestRecord{"c", " x", "AC"}}},
                // Multi-line sequences and empty lines.
                {"ignored\n>s1 comment\nACGT\nAC\n\nG\n>s2\n\nTT\nT\n", {TestRecord{"s1", "comment", "ACGTACG"}, TestRecord{"s2", "", "TTT"}}},
                // Windows line ends.
                {">s1 c\r\nACGT\r\nAC\r\n>s2\r\nT\r\n", {TestRecord{"s1", "c", "ACGTAC"}, TestRecord{"s2", "", "T"}}},
                // FASTQ, also with a quality string starting with '@' or '>'.
                {"@r1 c\nACGT\n+\n@III\n@r2\nAC\nGT\n+r2\n>I\nII\n@r3\nA\n+\nI", {TestRecord{"r1", "c", "ACGT"}, TestRecord{"r2", "", "ACGT"},
                                                                                TestRecord{"r3", "", "A"}}},
                // A header only.
                {">only", {TestRecord{"only", "", ""}}},
                {">tab\tcomment with\ttab\nA\n", {TestRecord{"tab", "comment with\ttab", "A"}}},
        };
        for (auto &t : tests) {
            // Small buffers make the records span several reads.
            for (size_t buffer_size : {size_t(1), size_t(2), size_t(3), size_t(7), size_t(64), size_t(1) << 16}) {
                EXPECT_EQ(t.want, ReadAllRecords(t.content, buffer_size)) << t.content << " with buffer " << buffer_size;
            }
            EXPECT_EQ(t.want, ReadAllRecords(t.content, 5, true)) << t.content << " gzipped";
        }
    }

    TEST(FastaReader, LongRecords) {
        std::string content;
        std::vector<TestRecord> want;
        for (int i = 0; i < 50; ++i) {
            std::string sequence;
            for (int j = 0; j < 100 * i + 3; ++j) sequence += "ACGT"[(i + j * j) % 4];
            std::string name = "sequence" + std::to_string(i);
            content += ">" + name + " some comment " + std::to_string(i) + "\n";
            // Lines of various lengths.
            for (size_t position = 0; position < sequence.size(); position += 1 + 13 * i) content += sequence.substr(position, 1 + 13 * i) + "\n";
            want.emplace_back(name, "some comment " + std::to_string(i), sequence);
        }
        for (size_t buffer_size : {size_t(16), size_t(1000), size_t(1) << 20}) {
            EXPECT_EQ(want, ReadAllRecords(content, buffer_size));
            EXPECT_EQ(want, ReadAllRecords(content, buffer_size, true));
        }
    }

    /// Read all records of the given content by several threads using chunks of the given size.
    std::vector<TestRecord> ReadAllRecordsInChunks(const std::string &content, size_t chunk_size, int threads, bool gzipped = false) {
        std::string path = (std::filesystem::temp_directory_path() / "kmercamel_fasta_chunks_test").string() + (gzipped ? ".gz" : ".fa");
        if (gzipped) {
            gzFile out = gzopen(path.c_str(), "wb");
            gzwrite(out, content.data(), content.size());
            gzclose(out);
        } else {
            std::ofstream out(path, std::ios::binary);
            out << content;
        }
        gzFile fp = OpenFile(path);
        std::vector<TestRecord> records;
        {
            ScopedThreads scoped(threads);
            ReadFastaInChunks<std::vector<TestRecord>>(fp,
                    [](FastaReader &reader, std::vector<TestRecord> &result) {
                        FastaReader::Record record;
                        while (reader.next(record)) {
                            result.emplace_back(std::string(record.name, record.name_length), std::string(record.comment, record.comment_length),
                                                std::string(record.sequence, record.length));
                        }
                    },
                    [&](std::vector<TestRecord> &result) { records.insert(records.end(), result.begin(), result.end()); },
                    chunk_size);
        }
        gzclose(fp);
        std::remove(path.c_str());
        return records;
    }

    // Reading in chunks by several threads gives the same records as reading the file at once.
    TEST(FastaReader, Chunks) {
        std::vector<std::string> contents = {
                "", "no header\n", ">a\nACGT\n", ">a b c\nACGT\n>b\n>c  x\nAC",
                "ignored\n>s1 comment\nACGT\nAC\n\nG\n>s2\n\nTT\nT\n",
                ">s1 c\r\nACGT\r\nAC\r\n>s2\r\nT\r\n",
                // FASTQ, also with a quality string starting with '@' or '>'.
                "@r1 c\nACGT\n+\n@III\n@r2\nAC\nGT\n+r2\n>I\nII\n@r3\nA\n+\nI",
                // The header of a record given by '@' in a file starting with a FASTA record.
                ">s1\nAC\n@s2 x\nGG\n>s3\nT\n",
                ">only", ">tab\tcomment with\ttab\nA\n", "junk > inside the first line\nACGT\n>second\nAA\n",
        };
        // Many records of various lengths.
        std::string many;
        for (int i = 0; i < 400; ++i) {
            many += ">" + std::to_string(i) + (i % 3 ? " ka:f:" + std::to_string(i) : "") + "\n";
            std::string sequence;
            for (int j = 0; j < (i * 37) % 150; ++j) sequence += "ACGT"[(i + j * j) % 4];
            for (size_t position = 0; position < sequence.size(); position += 1 + i % 70) many += sequence.substr(position, 1 + i % 70) + "\n";
        }
        contents.push_back(many);
        for (const std::string &content : contents) {
            const std::vector<TestRecord> want = ReadAllRecords(content, 64);
            for (size_t chunk_size : {size_t(1), size_t(2), size_t(5), size_t(40), size_t(1000), size_t(1) << 20}) {
                for (int threads : {1, 2, 5}) {
                    ASSERT_EQ(want, ReadAllRecordsInChunks(content, chunk_size, threads))
                            << content.substr(0, 60) << " with chunks of " << chunk_size << " and " << threads << " threads";
                }
            }
            ASSERT_EQ(want, ReadAllRecordsInChunks(content, 7, 3, true)) << content.substr(0, 60) << " gzipped";
        }
    }

    TEST(FastaReader, ChunksErrors) {
        EXPECT_THROW(ReadAllRecordsInChunks("@r1\nACGT\n+\nII\n", 64, 3), std::runtime_error);
    }

    TEST(FastaReader, TruncatedQuality) {
        EXPECT_THROW(ReadAllRecords("@r1\nACGT\n+\nII\n", 64), std::runtime_error);
    }
}
