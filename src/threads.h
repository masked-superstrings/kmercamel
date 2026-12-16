#pragma once

// Parallelization, following the design of kthread.c from minimap2 (https://github.com/lh3/minimap2):
//  - ParallelFor runs the iterations of a loop on several threads (as kt_for),
//  - OrderedPipeline processes a stream of items in three kinds of steps, namely producing an item (one at a time),
//    transforming it (several items at once), and consuming it in the order of production (as kt_pipeline,
//    where additionally the middle step may run for several items at once and there may be more final steps).
// The number of threads is a global setting (the -t option of the command line tool).

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <utility>
#include <vector>

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif

namespace threads_detail {
    inline int &Setting() {
        static int threads = 1;
        return threads;
    }

    /// Whether the current thread is executing a parallel section (nested sections run on the calling thread only).
    inline bool &InParallelSection() {
        static thread_local bool inside = false;
        return inside;
    }

    /// Threads which are started when first needed and then wait for work.
    class Pool {
        std::mutex mutex_;
        std::condition_variable start_cv_, done_cv_;
        std::vector<std::thread> workers_;
        // The current job: the first job_workers_ workers call invoke_(context_, the number of the worker + 1).
        void (*invoke_)(void *, int) = nullptr;
        void *context_ = nullptr;
        size_t job_workers_ = 0;
        uint64_t generation_ = 0;
        size_t running_ = 0;
        bool busy_ = false;
        bool stopping_ = false;

        void WorkerLoop(size_t index) {
            uint64_t seen = 0;
            std::unique_lock<std::mutex> lock(mutex_);
            for (;;) {
                start_cv_.wait(lock, [&] { return stopping_ || (generation_ != seen && index < job_workers_); });
                if (stopping_) return;
                seen = generation_;
                void (*invoke)(void *, int) = invoke_;
                void *context = context_;
                lock.unlock();
                invoke(context, int(index) + 1);
                lock.lock();
                if (--running_ == 0) done_cv_.notify_all();
            }
        }
    public:
        Pool() = default;
        Pool(const Pool &) = delete;
        Pool &operator=(const Pool &) = delete;
        ~Pool() {
            {
                std::lock_guard<std::mutex> lock(mutex_);
                stopping_ = true;
            }
            start_cv_.notify_all();
            for (std::thread &worker : workers_) worker.join();
        }

        static Pool &Instance() {
            static Pool pool;
            return pool;
        }

        /// Call invoke(context, t) for t = 0, ..., threads - 1 at once, each on its own thread (t = 0 on the calling
        /// one), and wait until all the calls return. The calls must not throw.
        /// Return false without calling anything if the pool is running another job.
        bool Run(int threads, void (*invoke)(void *, int), void *context) {
            std::unique_lock<std::mutex> lock(mutex_);
            if (busy_) return false;
            busy_ = true;
            try {
                while (workers_.size() + 1 < size_t(threads)) {
                    size_t index = workers_.size();
                    workers_.emplace_back([this, index] { WorkerLoop(index); });
                }
            } catch (...) {
                // The system does not allow more threads; use those that exist.
            }
            invoke_ = invoke;
            context_ = context;
            job_workers_ = running_ = std::min(workers_.size(), size_t(threads) - 1);
            ++generation_;
            lock.unlock();
            start_cv_.notify_all();
            invoke(context, 0);
            lock.lock();
            done_cv_.wait(lock, [&] { return running_ == 0; });
            job_workers_ = 0;
            busy_ = false;
            return true;
        }
    };

    /// Let the processor know that the thread is waiting in a loop for another thread.
    inline void Pause() {
#if defined(__x86_64__) || defined(__i386__)
        _mm_pause();
#elif defined(__aarch64__)
        __asm__ __volatile__("yield");
#endif
    }

    /// Call body(t) for t = 0, ..., threads - 1 at once and rethrow the first exception thrown by the calls.
    template <typename Body>
    void RunOnThreads(int threads, Body &&body) {
        if (threads <= 1 || InParallelSection()) {
            body(0);
            return;
        }
        struct Context {
            Body &body;
            std::mutex mutex;
            std::exception_ptr error;
        } context{body, {}, nullptr};
        auto invoke = [](void *pointer, int thread) {
            Context &context = *static_cast<Context *>(pointer);
            InParallelSection() = true;
            try {
                context.body(thread);
            } catch (...) {
                std::lock_guard<std::mutex> lock(context.mutex);
                if (!context.error) context.error = std::current_exception();
            }
            InParallelSection() = false;
        };
        if (!Pool::Instance().Run(threads, invoke, &context)) {
            body(0);
            return;
        }
        if (context.error) std::rethrow_exception(context.error);
    }
}

/// The number of threads used by the computations.
inline int Threads() { return threads_detail::Setting(); }
inline void SetThreads(int threads) { threads_detail::Setting() = threads < 1 ? 1 : threads; }

/// Sets the number of threads for the lifetime of the object; meant for tests.
class ScopedThreads {
    int previous_;
public:
    explicit ScopedThreads(int threads) : previous_(Threads()) { SetThreads(threads); }
    ScopedThreads(const ScopedThreads &) = delete;
    ScopedThreads &operator=(const ScopedThreads &) = delete;
    ~ScopedThreads() { SetThreads(previous_); }
};

/// Call body(i, thread) for each i < count, where thread is the number of the thread making the call (from 0 to
/// threads - 1). The iterations are distributed among the threads dynamically, so they may take different times.
template <typename Body>
void ParallelFor(size_t count, Body &&body, int threads = Threads()) {
    if (size_t(threads) > count) threads = int(count);
    if (threads <= 1 || threads_detail::InParallelSection()) {
        for (size_t i = 0; i < count; ++i) body(i, 0);
        return;
    }
    std::atomic<size_t> next{0};
    std::atomic<bool> failed{false};
    threads_detail::RunOnThreads(threads, [&](int thread) {
        try {
            for (;;) {
                size_t i = next.fetch_add(1, std::memory_order_relaxed);
                if (i >= count || failed.load(std::memory_order_relaxed)) break;
                body(i, thread);
            }
        } catch (...) {
            failed.store(true, std::memory_order_relaxed);
            throw;
        }
    });
}

/// Split the range [0, count) into at most `parts` consecutive ranges of nearly equal sizes with at least
/// min_size elements each (if possible), and call body(begin, end, part) for each of them at once.
/// The ranges depend only on count, parts, and min_size. Return the number of the ranges.
inline size_t RangeParts(size_t count, size_t parts, size_t min_size) {
    if (min_size < 1) min_size = 1;
    if (parts > count / min_size) parts = count / min_size;
    return parts < 1 ? 1 : parts;
}
template <typename Body>
void ParallelRanges(size_t count, size_t parts, Body &&body) {
    if (parts < 1) parts = 1;
    ParallelFor(parts, [&](size_t part, int) {
        body(count / parts * part + std::min(part, count % parts),
             count / parts * (part + 1) + std::min(part + 1, count % parts), part);
    });
}

/// A pipeline processing a stream of items of the given type:
///  - produce(item) fills in the next item and returns false if there is none; it is called by one thread at a time,
///  - transform(item, thread) is called for several items at once,
///  - each of the sinks is then called for the items in the order in which they were produced, by one thread at
///    a time; different sinks may run at once (e.g., when each of them writes to its own file).
/// At most max_pending items exist at a time.
///
/// A thread which has produced an item goes on producing while other threads take care of the items (so that,
/// e.g., a single thread keeps decompressing the input), unless there are too many unfinished items.
/// Threads without work sleep and are woken up one by one when there is work for them.
template <typename Item>
class OrderedPipeline {
    struct Slot {
        Item item;
        bool transformed = false;
    };
    enum class Action { NONE, SINK, TRANSFORM, PRODUCE };

    std::mutex mutex_;
    std::condition_variable changed_;
    /// The items which were produced and not yet consumed by all sinks; the first one has the number base_.
    std::deque<Slot> slots_;
    /// The numbers of the first item which is not consumed by all sinks, of the first one whose transformation
    /// has not started, and of the first one which is not produced.
    size_t base_ = 0, next_transform_ = 0, produced_ = 0;
    size_t max_pending_ = 0;
    bool producing_ = false, end_ = false;
    std::vector<size_t> sink_next_;
    std::vector<char> sink_active_;
    /// The number of threads waiting for work.
    size_t waiting_ = 0;
    bool single_thread_ = true;
    std::exception_ptr error_;

    /// Find a sink which may consume its next item.
    bool SinkReady(size_t &sink) const {
        for (sink = 0; sink < sinks.size(); ++sink) {
            if (!sink_active_[sink] && sink_next_[sink] < produced_ && slots_[sink_next_[sink] - base_].transformed) return true;
        }
        return false;
    }
    bool TransformReady() const { return next_transform_ < produced_; }
    bool ProduceReady() const { return !end_ && !producing_ && produced_ - base_ < max_pending_; }

    void Work(int thread) {
        std::unique_lock<std::mutex> lock(mutex_);
        // Whether the last thing done by this thread was producing an item.
        bool producer = false;
        while (!error_) {
            Action action = Action::NONE;
            size_t sink = 0;
            if (producer && !single_thread_ && ProduceReady()) action = Action::PRODUCE;
            else if (SinkReady(sink)) action = Action::SINK;
            else if (TransformReady()) action = Action::TRANSFORM;
            else if (ProduceReady()) action = Action::PRODUCE;
            producer = false;
            if (action == Action::NONE) {
                if (end_ && base_ == produced_) break;
                ++waiting_;
                changed_.wait(lock);
                --waiting_;
                continue;
            }
            Slot *slot = nullptr;
            if (action == Action::SINK) {
                sink_active_[sink] = true;
                slot = &slots_[sink_next_[sink] - base_];
            } else if (action == Action::TRANSFORM) {
                slot = &slots_[next_transform_++ - base_];
            } else {
                producing_ = true;
            }
            // Wake up another thread if there is more work.
            size_t other;
            if (waiting_ > 0 && (SinkReady(other) || TransformReady() || ProduceReady())) changed_.notify_one();
            lock.unlock();
            // (References to the items in the queue stay valid when other items are added and removed.)
            Slot fresh;
            bool produced = false;
            try {
                if (action == Action::SINK) sinks[sink](slot->item);
                else if (action == Action::TRANSFORM) transform(slot->item, thread);
                else produced = produce(fresh.item);
                lock.lock();
            } catch (...) {
                lock.lock();
                if (!error_) error_ = std::current_exception();
            }
            if (action == Action::SINK) {
                sink_active_[sink] = false;
                ++sink_next_[sink];
                // Release the items consumed by all sinks.
                size_t consumed = sink_next_[0];
                for (size_t next : sink_next_) consumed = std::min(consumed, next);
                while (base_ < consumed) {
                    slots_.pop_front();
                    ++base_;
                }
            } else if (action == Action::TRANSFORM) {
                slot->transformed = true;
            } else {
                producing_ = false;
                if (produced) {
                    slots_.push_back(std::move(fresh));
                    ++produced_;
                    producer = true;
                } else {
                    end_ = true;
                }
            }
        }
        // The other threads have to find out that the work is finished or has failed.
        changed_.notify_all();
    }
public:
    std::function<bool(Item &)> produce;
    std::function<void(Item &, int)> transform;
    std::vector<std::function<void(Item &)>> sinks;

    /// Run the pipeline until all items are consumed; rethrow the first exception thrown by a step.
    void Run(int threads = Threads(), size_t max_pending = 0) {
        if (threads < 1) threads = 1;
        max_pending_ = max_pending ? max_pending : 2 * size_t(threads) + 2;
        single_thread_ = threads == 1 || threads_detail::InParallelSection();
        // (Without sinks, the items are released once they are transformed.)
        if (sinks.empty()) sinks.emplace_back([](Item &) {});
        sink_next_.assign(sinks.size(), 0);
        sink_active_.assign(sinks.size(), 0);
        threads_detail::RunOnThreads(threads, [&](int thread) { Work(thread); });
        if (error_) std::rethrow_exception(error_);
    }
};
