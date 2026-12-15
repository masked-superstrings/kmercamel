#pragma once

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>

#include <zlib.h>

#include "sequences.h"
#include "threads.h"

namespace fasta_detail {
    /// Read up to the given number of bytes of the (decompressed) file; return their number, which is 0 only at
    /// the end of the file.
    inline size_t ReadFile(gzFile file, char *buffer, size_t space) {
        if (space > (size_t(1) << 30)) space = size_t(1) << 30;
        int got = gzread(file, buffer, (unsigned)space);
        if (got < 0) {
            int error;
            const char *message = gzerror(file, &error);
            throw std::runtime_error(std::string("error while reading the input: ") + message);
        }
        if (got == 0) {
            int error;
            const char *message = gzerror(file, &error);
            if (error != Z_OK && error != Z_STREAM_END) {
                throw std::runtime_error(std::string("error while reading the input: ") + message);
            }
        }
        return size_t(got);
    }
}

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
    /// Whether the buffer was allocated by the reader.
    bool owns_buffer_ = true;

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
        size_t got = fasta_detail::ReadFile(file_, buffer_ + end_, capacity_ - end_);
        if (got == 0) eof_ = true;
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
    /// A reader of the records in the given data, which may be modified and must be followed by a place for one
    /// more character.
    FastaReader(char *data, size_t size) : file_(nullptr), buffer_(data), capacity_(size), end_(size), eof_(true), owns_buffer_(false) {
        buffer_[end_] = '\0';
    }
    FastaReader(const FastaReader &) = delete;
    FastaReader &operator=(const FastaReader &) = delete;
    ~FastaReader() {
        if (owns_buffer_) std::free(buffer_);
    }

    /// Put the given data, which were already read from the file, in front of the rest of the file.
    /// May be called only before reading the first record.
    void preload(const char *data, size_t size) {
        if (capacity_ < 2 * size) {
            char *buffer = static_cast<char *>(std::realloc(buffer_, 2 * size + 1));
            if (buffer == nullptr) throw std::bad_alloc();
            buffer_ = buffer;
            capacity_ = 2 * size;
        }
        std::memcpy(buffer_, data, size);
        begin_ = 0;
        end_ = size;
        buffer_[end_] = '\0';
    }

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

/// Cuts a FASTA or FASTQ file into chunks consisting of whole records, which can be parsed independently of each
/// other. A file starting with a FASTA record is cut at lines starting with '>' without being parsed.
/// Other files (in FASTQ, a line starting with '@' need not be a header) are parsed here and their records are
/// passed on as FASTA records.
class FastaChunkSource {
    gzFile file_;
    const size_t chunk_size_;
    /// The data which were read from the file behind the last chunk.
    RawVector<char> carry_;
    size_t carry_size_ = 0;
    bool started_ = false, eof_ = false;
    /// Parses the file if it is not cut without parsing.
    std::unique_ptr<FastaReader> parser_;

    size_t Read(char *buffer, size_t space) {
        if (eof_ || space == 0) return 0;
        size_t got = fasta_detail::ReadFile(file_, buffer, space);
        if (got == 0) eof_ = true;
        return got;
    }

    /// Find out by the beginning of the file how it is going to be cut.
    void Start() {
        started_ = true;
        const size_t probe = chunk_size_ < (size_t(1) << 16) ? chunk_size_ : (size_t(1) << 16);
        carry_.resize(probe);
        while (!eof_ && carry_size_ < probe) carry_size_ += Read(carry_.data() + carry_size_, probe - carry_size_);
        // As in FastaReader, the first record starts with the first of the characters '>' and '@'.
        size_t first = 0;
        while (first < carry_size_ && carry_[first] != '>' && carry_[first] != '@') ++first;
        if (first < carry_size_ && carry_[first] == '>') return;
        parser_.reset(new FastaReader(file_));
        parser_->preload(carry_.data(), carry_size_);
        carry_size_ = 0;
    }

    size_t NextParsed(RawVector<char> &buffer) {
        if (buffer.size() < chunk_size_ + 1) buffer.resize(chunk_size_ + 1);
        size_t size = 0;
        FastaReader::Record record;
        while (size < chunk_size_ && parser_->next(record)) {
            const size_t needed = record.name_length + record.comment_length + record.length + 4;
            if (buffer.size() < size + needed + 1) buffer.resize(std::max(2 * buffer.size(), size + needed + 1));
            char *out = buffer.data() + size;
            *out++ = '>';
            std::memcpy(out, record.name, record.name_length);
            out += record.name_length;
            if (record.comment_length) {
                *out++ = ' ';
                std::memcpy(out, record.comment, record.comment_length);
                out += record.comment_length;
            }
            *out++ = '\n';
            std::memcpy(out, record.sequence, record.length);
            out += record.length;
            *out++ = '\n';
            size = out - buffer.data();
        }
        return size;
    }
public:
    /// The file is not closed by the source.
    explicit FastaChunkSource(gzFile file, size_t chunk_size = size_t(1) << 20) : file_(file), chunk_size_(chunk_size < 1 ? 1 : chunk_size) {
        gzbuffer(file_, 1 << 16);
    }

    /// Put the next chunk into the buffer (enlarging it if needed, so that there is a place for one more character
    /// behind the chunk) and return the size of the chunk; return 0 at the end of the file.
    size_t next(RawVector<char> &buffer) {
        if (!started_) Start();
        if (parser_) return NextParsed(buffer);
        size_t size = carry_size_;
        if (buffer.size() < chunk_size_ + size + 1) buffer.resize(chunk_size_ + size + 1);
        if (size) std::memcpy(buffer.data(), carry_.data(), size);
        carry_size_ = 0;
        // The characters from this position on were not examined when looking for the last record.
        size_t unexamined = 1;
        for (;;) {
            while (!eof_ && size + 1 < buffer.size()) size += Read(buffer.data() + size, buffer.size() - 1 - size);
            if (eof_) return size;
            // The chunk ends before the last line starting with '>' (which is not at its beginning).
            for (size_t i = size - 1; i >= unexamined; --i) {
                if (buffer[i] != '>' || buffer[i - 1] != '\n') continue;
                carry_size_ = size - i;
                if (carry_.size() < carry_size_) carry_.resize(carry_size_);
                std::memcpy(carry_.data(), buffer.data() + i, carry_size_);
                return i;
            }
            // A record which does not fit into the buffer.
            unexamined = size;
            buffer.resize(2 * buffer.size());
        }
    }
};

/// Read the given FASTA or FASTQ file by several threads. The file is cut into chunks of whole records;
/// parse(reader, result) is called for each chunk with a reader of its records and with an empty result
/// (for several chunks at once), and consume(result) is then called for the chunks in their order in the file.
template <typename Result, typename ParseF, typename ConsumeF>
void ReadFastaInChunks(gzFile file, ParseF &&parse, ConsumeF &&consume, size_t chunk_size = size_t(1) << 20) {
    struct Chunk {
        RawVector<char> text;
        size_t size = 0;
        Result result;
    };
    FastaChunkSource source(file, chunk_size);
    // The buffers of the consumed chunks are used again.
    std::mutex buffers_mutex;
    std::vector<RawVector<char>> buffers;
    OrderedPipeline<Chunk> pipeline;
    pipeline.produce = [&](Chunk &chunk) {
        {
            std::lock_guard<std::mutex> lock(buffers_mutex);
            if (!buffers.empty()) {
                chunk.text = std::move(buffers.back());
                buffers.pop_back();
            }
        }
        chunk.size = source.next(chunk.text);
        return chunk.size > 0;
    };
    pipeline.transform = [&](Chunk &chunk, int) {
        FastaReader reader(chunk.text.data(), chunk.size);
        parse(reader, chunk.result);
    };
    pipeline.sinks.emplace_back([&](Chunk &chunk) {
        consume(chunk.result);
        std::lock_guard<std::mutex> lock(buffers_mutex);
        buffers.push_back(std::move(chunk.text));
    });
    pipeline.Run();
}
