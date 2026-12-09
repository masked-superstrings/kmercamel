#pragma once

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <new>
#include <stdexcept>
#include <string>

#include <zlib.h>

/// A parser of (optionally gzipped) FASTA and FASTQ files reading the input in large blocks.
///
/// It follows the conventions of kseq.h: the name of a record ends with the first white space and the rest of the header
/// line is the comment, the sequence may span multiple lines, a record ends at a line starting with '>' or '@',
/// a line starting with '+' is followed by the quality string of the length of the sequence, which is skipped,
/// and everything before the first header is ignored.
class FastaReader {
    gzFile file_;
    char *buffer_;
    size_t capacity_;
    /// The not yet parsed data are at the positions from begin_ to end_.
    size_t begin_ = 0, end_ = 0;
    bool eof_ = false;
    /// Whether the character at begin_ is known to start a header.
    bool at_header_ = false;

    /// Read more data, keeping only the data from the given position on (moved to the beginning of the buffer).
    void refill(size_t keep) {
        size_t kept = end_ - keep;
        if (keep > 0 && kept > 0) std::memmove(buffer_, buffer_ + keep, kept);
        end_ = kept;
        if (capacity_ - end_ <= capacity_ / 2) {
            // The current record is too large for the buffer.
            size_t capacity = 2 * capacity_;
            char *buffer = static_cast<char *>(std::realloc(buffer_, capacity + 1));
            if (buffer == nullptr) throw std::bad_alloc();
            buffer_ = buffer;
            capacity_ = capacity;
        }
        size_t space = capacity_ - end_;
        if (space > (size_t(1) << 30)) space = size_t(1) << 30;
        int got = gzread(file_, buffer_ + end_, (unsigned)space);
        if (got < 0) {
            int error;
            const char *message = gzerror(file_, &error);
            throw std::runtime_error(std::string("error while reading the input: ") + message);
        }
        if (got == 0) {
            eof_ = true;
            int error;
            const char *message = gzerror(file_, &error);
            if (error != Z_OK && error != Z_STREAM_END) {
                throw std::runtime_error(std::string("error while reading the input: ") + message);
            }
        }
        end_ += got;
        buffer_[end_] = '\0';
    }
public:
    struct Record {
        const char *name = nullptr;
        size_t name_length = 0;
        const char *comment = nullptr;
        size_t comment_length = 0;
        /// The sequence without line breaks; it may be modified.
        char *sequence = nullptr;
        size_t length = 0;
    };

    /// The file is not closed by the reader.
    explicit FastaReader(gzFile file, size_t buffer_size = size_t(1) << 18) : file_(file), capacity_(buffer_size < 2 ? 2 : buffer_size) {
        // Increase the internal buffer of zlib (has to be done before the first read). Data are decompressed directly
        // to the buffer of the reader when there is a place for at least two internal buffers.
        gzbuffer(file_, 1 << 16);
        buffer_ = static_cast<char *>(std::malloc(capacity_ + 1));
        if (buffer_ == nullptr) throw std::bad_alloc();
        buffer_[0] = '\0';
    }
    FastaReader(const FastaReader &) = delete;
    FastaReader &operator=(const FastaReader &) = delete;
    ~FastaReader() { std::free(buffer_); }

    /// Read the next record; return false if there is none.
    /// The record is valid until the next call. The name, comment and sequence are not null-terminated,
    /// but each of them is followed by a character which is not a part of it (so, e.g., numbers may be parsed safely).
    bool next(Record &record) {
        // Find the header.
        if (!at_header_) {
            for (;;) {
                while (begin_ < end_ && buffer_[begin_] != '>' && buffer_[begin_] != '@') ++begin_;
                if (begin_ < end_) break;
                if (eof_) return false;
                refill(end_);
                begin_ = 0;
            }
        }
        at_header_ = false;

        // The start of the record in the buffer; all positions below are relative to it.
        size_t start = begin_;
        auto available = [&](size_t position) {
            // Whether there is a character at the position; reads more data if needed.
            while (start + position >= end_) {
                if (eof_) return false;
                refill(start);
                start = 0;
            }
            return true;
        };
        // Return the position of the end of the line containing the given position (i.e., of '\n' or of the end of data).
        auto line_end = [&](size_t position) {
            for (;;) {
                size_t length = end_ - start - position;
                const char *newline = length ? static_cast<const char *>(std::memchr(buffer_ + start + position, '\n', length)) : nullptr;
                if (newline != nullptr) return size_t(newline - (buffer_ + start));
                position = end_ - start;
                if (eof_) return position;
                refill(start);
                start = 0;
            }
        };
        // Return the position of the end of the content of the line ending at the given position (without '\r').
        auto content_end = [&](size_t line_begin, size_t end) {
            return (end > line_begin && buffer_[start + end - 1] == '\r') ? end - 1 : end;
        };

        // The header line.
        size_t header_end = line_end(1);
        size_t header_content_end = content_end(1, header_end);
        size_t name_end = 1;
        while (name_end < header_content_end && !is_space(buffer_[start + name_end])) ++name_end;
        size_t comment_begin = name_end < header_content_end ? name_end + 1 : header_content_end;

        // The lines of the sequence are moved to follow one another.
        size_t position = header_end + 1;
        size_t sequence_begin = position, sequence_length = 0;
        bool quality = false;
        while (available(position)) {
            char first = buffer_[start + position];
            if (first == '>' || first == '@') {
                at_header_ = true;
                break;
            }
            if (first == '+') {
                quality = true;
                break;
            }
            size_t end = line_end(position);
            size_t content = content_end(position, end);
            if (content > position) {
                if (sequence_length == 0) sequence_begin = position;
                else if (sequence_begin + sequence_length != position) {
                    std::memmove(buffer_ + start + sequence_begin + sequence_length, buffer_ + start + position, content - position);
                }
                sequence_length += content - position;
            }
            position = end + 1;
        }
        if (quality) {
            // Skip the line with '+' and then the quality string.
            position = line_end(position) + 1;
            size_t quality_length = 0;
            do {
                if (!available(position)) break;
                size_t end = line_end(position);
                quality_length += content_end(position, end) - position;
                position = end + 1;
            } while (quality_length < sequence_length);
            if (quality_length != sequence_length) throw std::runtime_error("the quality string of a FASTQ record has a wrong length");
        }

        begin_ = start + position < end_ ? start + position : end_;
        record.name = buffer_ + start + 1;
        record.name_length = name_end - 1;
        record.comment = buffer_ + start + comment_begin;
        record.comment_length = header_content_end - comment_begin;
        record.sequence = buffer_ + start + sequence_begin;
        record.length = sequence_length;
        return true;
    }
private:
    static bool is_space(char c) {
        // A space or one of the characters from '\t' to '\r'.
        return c == ' ' || (unsigned char)(c - '\t') <= '\r' - '\t';
    }
};
