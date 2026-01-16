#include "memory_tracker.hpp"
#include <iostream>

size_t& g_current_memory_usage()
{
    static size_t current_memory_usage = 0;
    return current_memory_usage;
}

size_t& g_peak_memory_usage()
{
    static size_t peak_memory_usage = 0;
    return peak_memory_usage;
}
#if __TRACK_MEMORY__
void* operator new(size_t size)
{
    void* ptr = malloc(size);
    if (!ptr) {
        throw std::bad_alloc();
    }

    if (omp_in_parallel()) {
        current_memory_usage += size;
        peak_memory_usage = std::max(peak_memory_usage, current_memory_usage);
    }

    g_current_memory_usage() += size;
    g_peak_memory_usage() = std::max(g_peak_memory_usage(), g_current_memory_usage());
    return ptr;
}

void operator delete(void* ptr, size_t size) noexcept
{
    if (omp_in_parallel()) {
        current_memory_usage -= size;
    }
    g_current_memory_usage() -= size;
    free(ptr);
}

void operator delete(void* ptr) noexcept
{
    free(ptr);
}

#endif
void initialize_tracker()
{
    std::lock_guard<std::mutex> lock(mtx);
    int max_threads = omp_get_max_threads();
    if (all_threads_peak_memory.size() < max_threads) {
        all_threads_peak_memory.resize(max_threads, 0);
    }
    std::fill(all_threads_peak_memory.begin(), all_threads_peak_memory.end(), 0);
}

void record_thread_peak_memory()
{
    int thread_id = omp_get_thread_num();
    if (thread_id < all_threads_peak_memory.size()) {
        all_threads_peak_memory[thread_id] = peak_memory_usage;
    }
}
