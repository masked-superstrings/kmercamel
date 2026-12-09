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

    TEST(FastaReader, TruncatedQuality) {
        EXPECT_THROW(ReadAllRecords("@r1\nACGT\n+\nII\n", 64), std::runtime_error);
    }
}
