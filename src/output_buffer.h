#pragma once

#include <algorithm>
#include <cstring>
#include <mutex>
#include <ostream>
#include <vector>

#include "sequences.h"
#include "threads.h"

/// A buffer for writing to a stream in large blocks; without a stream, it keeps everything written to it.
class OutputBuffer {
    std::ostream *stream_;
    RawVector<char> buffer_;
    size_t used_ = 0;
public:
    explicit OutputBuffer(std::ostream &stream, size_t capacity = 1 << 18) : stream_(&stream), buffer_(capacity) {}
    OutputBuffer() : stream_(nullptr) {}
    OutputBuffer(const OutputBuffer &) = delete;
    OutputBuffer &operator=(const OutputBuffer &) = delete;
    OutputBuffer(OutputBuffer &&other) noexcept : stream_(other.stream_), buffer_(std::move(other.buffer_)), used_(other.used_) {
        other.used_ = 0;
    }
    OutputBuffer &operator=(OutputBuffer &&other) noexcept {
        if (this != &other) {
            flush();
            stream_ = other.stream_;
            buffer_ = std::move(other.buffer_);
            used_ = other.used_;
            other.used_ = 0;
        }
        return *this;
    }
    ~OutputBuffer() { flush(); }
    void flush() {
        if (stream_ == nullptr) return;
        if (used_) stream_->write(buffer_.data(), used_);
        used_ = 0;
    }
    /// What was written to a buffer without a stream.
    char *data() { return buffer_.data(); }
    const char *data() const { return buffer_.data(); }
    size_t size() const { return used_; }
    /// Forget what was written to a buffer without a stream.
    void clear() { used_ = 0; }
    /// Return a place for writing the given number of characters, which then count as written.
    /// Up to the given number of other characters may be written behind them (and overwritten later).
    char *reserve(size_t length, size_t overrun = 0) {
        if (buffer_.size() - used_ < length + overrun) {
            flush();
            if (buffer_.size() - used_ < length + overrun) buffer_.resize(used_ + length + overrun);
        }
        char *place = buffer_.data() + used_;
        used_ += length;
        return place;
    }
    void fill(char c, size_t length) {
        if (length <= 64) {
            // Short runs are written in pieces of a fixed size, which is faster than for a general size.
            char *place = reserve(length, 16);
            for (size_t i = 0; i < length; i += 16) std::memset(place + i, c, 16);
            return;
        }
        if (stream_ == nullptr) {
            std::memset(reserve(length), c, length);
            return;
        }
        while (length > 0) {
            size_t part = std::min(length, buffer_.size());
            std::memset(reserve(part), c, part);
            length -= part;
        }
    }
    void put(char c) { *reserve(1) = c; }
};

/// Write output consisting of `count` consecutive items to the given streams using several threads.
/// The items are split into batches of the given size; for each batch, format(begin, end, buffers, state) is called
/// (for several batches at once) to write the output for the items from begin to end - 1 for each stream to
/// the corresponding buffer, with a default-constructed state of the given type. Then, in the order of the batches,
/// finish(state, buffers) is called (it may still change the output for the first stream) and the buffers are
/// written to the streams (the streams are written at the same time).
template <typename State, typename FormatF, typename FinishF>
void WriteInBatches(size_t count, size_t batch_size, const std::vector<std::ostream *> &streams, FormatF &&format, FinishF &&finish) {
    struct Batch {
        size_t begin = 0, end = 0;
        std::vector<OutputBuffer> buffers;
        State state;
    };
    // The buffers which were written to the streams are used again.
    std::mutex unused_mutex;
    std::vector<OutputBuffer> unused;
    size_t next = 0;
    OrderedPipeline<Batch> pipeline;
    pipeline.produce = [&](Batch &batch) {
        if (next >= count) return false;
        batch.begin = next;
        batch.end = next = std::min(count, next + batch_size);
        return true;
    };
    pipeline.transform = [&](Batch &batch, int) {
        batch.buffers.resize(streams.size());
        {
            std::lock_guard<std::mutex> lock(unused_mutex);
            for (OutputBuffer &buffer : batch.buffers) {
                if (unused.empty()) break;
                buffer = std::move(unused.back());
                unused.pop_back();
            }
        }
        format(batch.begin, batch.end, batch.buffers, batch.state);
    };
    for (size_t i = 0; i < streams.size(); ++i) {
        pipeline.sinks.emplace_back([&, i](Batch &batch) {
            if (i == 0) finish(batch.state, batch.buffers);
            OutputBuffer &buffer = batch.buffers[i];
            if (buffer.size()) streams[i]->write(buffer.data(), buffer.size());
            buffer.clear();
            std::lock_guard<std::mutex> lock(unused_mutex);
            unused.push_back(std::move(buffer));
        });
    }
    pipeline.Run(Threads(), size_t(Threads()) + 4);
}
