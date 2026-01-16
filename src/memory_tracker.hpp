#pragma once
#include <algorithm>
#include <mutex>
#include <omp.h>
#include <vector>
#define __TRACK_MEMORY__ 0

inline thread_local size_t current_memory_usage = 0;
inline thread_local size_t peak_memory_usage = 0;

size_t& g_current_memory_usage();
size_t& g_peak_memory_usage();

class ScopedMemoryTracter {
public:
    double& peak_usage;
    ScopedMemoryTracter(double& peak_usage)
        : peak_usage(peak_usage)
    {
        g_peak_memory_usage() = 0;
        g_current_memory_usage() = 0;
    }

    ~ScopedMemoryTracter()
    {
        peak_usage = g_peak_memory_usage();
    }
    ScopedMemoryTracter(const ScopedMemoryTracter&) = delete;
    ScopedMemoryTracter& operator=(const ScopedMemoryTracter&) = delete;
    ScopedMemoryTracter(ScopedMemoryTracter&&) = delete;
    ScopedMemoryTracter& operator=(ScopedMemoryTracter&&) = delete;
};

inline std::vector<size_t> all_threads_peak_memory;
inline std::mutex mtx;

void initialize_tracker();

void record_thread_peak_memory();
