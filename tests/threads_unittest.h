#pragma once
#include "../src/threads.h"

#include <atomic>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "gtest/gtest.h"

namespace {
    TEST(Threads, ParallelFor) {
        for (int threads : {1, 2, 3, 8}) {
            for (size_t count : {size_t(0), size_t(1), size_t(2), size_t(7), size_t(1000)}) {
                std::vector<int> calls(count, 0);
                std::vector<int> used_threads(count, -1);
                ParallelFor(count, [&](size_t i, int thread) {
                    ++calls[i];
                    used_threads[i] = thread;
                }, threads);
                for (size_t i = 0; i < count; ++i) {
                    ASSERT_EQ(1, calls[i]) << "threads=" << threads << " count=" << count;
                    ASSERT_GE(used_threads[i], 0);
                    ASSERT_LT(used_threads[i], threads);
                }
            }
        }
    }

    TEST(Threads, ParallelForUsesTheSetting) {
        ScopedThreads threads(4);
        EXPECT_EQ(4, Threads());
        std::atomic<size_t> sum{0};
        ParallelFor(100, [&](size_t i, int thread) {
            EXPECT_LT(thread, 4);
            sum += i;
        });
        EXPECT_EQ(size_t(4950), sum.load());
        {
            ScopedThreads more(7);
            EXPECT_EQ(7, Threads());
        }
        EXPECT_EQ(4, Threads());
    }

    TEST(Threads, ParallelForNested) {
        std::atomic<size_t> calls{0};
        ParallelFor(8, [&](size_t, int) {
            // The inner loop runs on the calling thread only.
            ParallelFor(10, [&](size_t, int thread) {
                EXPECT_EQ(0, thread);
                ++calls;
            }, 4);
        }, 4);
        EXPECT_EQ(size_t(80), calls.load());
    }

    TEST(Threads, ParallelForException) {
        for (int threads : {1, 4}) {
            EXPECT_THROW(ParallelFor(100, [&](size_t i, int) {
                if (i == 37) throw std::invalid_argument("failed");
            }, threads), std::invalid_argument);
        }
        // The threads can be used again.
        std::atomic<size_t> calls{0};
        ParallelFor(50, [&](size_t, int) { ++calls; }, 4);
        EXPECT_EQ(size_t(50), calls.load());
    }

    TEST(Threads, ParallelRanges) {
        for (size_t count : {size_t(0), size_t(1), size_t(10), size_t(1001)}) {
            for (size_t wanted : {size_t(1), size_t(3), size_t(16)}) {
                for (size_t min_size : {size_t(1), size_t(4), size_t(5000)}) {
                    const size_t parts = RangeParts(count, wanted, min_size);
                    ASSERT_GE(parts, size_t(1));
                    ASSERT_LE(parts, wanted);
                    if (parts > 1) { ASSERT_GE(count / parts, min_size); }
                    std::vector<std::pair<size_t, size_t>> ranges(parts, {~size_t(0), ~size_t(0)});
                    ScopedThreads threads(4);
                    ParallelRanges(count, parts, [&](size_t begin, size_t end, size_t part) { ranges[part] = {begin, end}; });
                    size_t expected_begin = 0;
                    for (size_t part = 0; part < parts; ++part) {
                        ASSERT_EQ(expected_begin, ranges[part].first);
                        ASSERT_LE(ranges[part].first, ranges[part].second);
                        expected_begin = ranges[part].second;
                    }
                    ASSERT_EQ(count, expected_begin);
                }
            }
        }
    }

    TEST(Threads, OrderedPipeline) {
        for (int threads : {1, 2, 3, 8}) {
            for (size_t count : {size_t(0), size_t(1), size_t(5), size_t(300)}) {
                for (size_t sink_count : {size_t(0), size_t(1), size_t(3)}) {
                    struct Item {
                        size_t number = 0;
                        size_t square = 0;
                    };
                    size_t next = 0;
                    std::atomic<int> producing{0};
                    std::atomic<size_t> transformed{0};
                    std::vector<std::vector<size_t>> consumed(sink_count);
                    std::vector<std::atomic<int>> consuming(sink_count);
                    for (auto &flag : consuming) flag = 0;
                    OrderedPipeline<Item> pipeline;
                    pipeline.produce = [&](Item &item) {
                        // One thread at a time.
                        EXPECT_EQ(1, ++producing);
                        bool more = next < count;
                        if (more) item.number = next++;
                        --producing;
                        return more;
                    };
                    pipeline.transform = [&](Item &item, int thread) {
                        EXPECT_LT(thread, threads);
                        item.square = item.number * item.number;
                        ++transformed;
                    };
                    for (size_t sink = 0; sink < sink_count; ++sink) {
                        pipeline.sinks.emplace_back([&, sink](Item &item) {
                            EXPECT_EQ(1, ++consuming[sink]);
                            EXPECT_EQ(item.number * item.number, item.square);
                            consumed[sink].push_back(item.number);
                            --consuming[sink];
                        });
                    }
                    pipeline.Run(threads, 1 + count % 5);
                    ASSERT_EQ(count, transformed.load());
                    for (size_t sink = 0; sink < sink_count; ++sink) {
                        ASSERT_EQ(count, consumed[sink].size()) << "threads=" << threads << " sinks=" << sink_count;
                        for (size_t i = 0; i < count; ++i) ASSERT_EQ(i, consumed[sink][i]);
                    }
                }
            }
        }
    }

    TEST(Threads, OrderedPipelineException) {
        for (int threads : {1, 4}) {
            for (int failing_step = 0; failing_step < 3; ++failing_step) {
                size_t next = 0;
                OrderedPipeline<size_t> pipeline;
                pipeline.produce = [&](size_t &item) {
                    if (failing_step == 0 && next == 20) throw std::runtime_error("produce");
                    item = next++;
                    return item < 100;
                };
                pipeline.transform = [&](size_t &item, int) {
                    if (failing_step == 1 && item == 20) throw std::runtime_error("transform");
                };
                pipeline.sinks.emplace_back([&](size_t &item) {
                    if (failing_step == 2 && item == 20) throw std::runtime_error("sink");
                });
                EXPECT_THROW(pipeline.Run(threads), std::runtime_error) << "threads=" << threads << " step=" << failing_step;
            }
        }
    }
}
