#pragma once

#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>

// ─────────────────────────────────────────────────────────────────────────────
// CUDA_CHECK(call)
//
// Wraps any CUDA Runtime API call and aborts if the returned status is not
// cudaSuccess.  Usage:
//   CUDA_CHECK(cudaMalloc(&ptr, bytes));
//   CUDA_CHECK(cudaMemcpy(...));
//
// After kernel launches, validate with:
//   CUDA_CHECK(cudaGetLastError());
//   CUDA_CHECK(cudaDeviceSynchronize());  // optional, only in debug builds
// ─────────────────────────────────────────────────────────────────────────────
#define CUDA_CHECK(call)                                                       \
    do {                                                                       \
        cudaError_t __err = (call);                                            \
        if (__err != cudaSuccess) {                                            \
            std::fprintf(stderr,                                               \
                         "[CUDA ERROR] %s:%d  call: %s\n"                     \
                         "             code: %d (%s)\n",                      \
                         __FILE__, __LINE__, #call,                            \
                         static_cast<int>(__err),                              \
                         cudaGetErrorString(__err));                           \
            std::abort();                                                      \
        }                                                                      \
    } while (0)

// ─────────────────────────────────────────────────────────────────────────────
// CUDA_CHECK_KERNEL()
//
// Checks for errors immediately after a kernel launch.
// Must be called right after the <<<...>>> invocation.
//   my_kernel<<<grid, block>>>(...);
//   CUDA_CHECK_KERNEL();
// ─────────────────────────────────────────────────────────────────────────────
#define CUDA_CHECK_KERNEL()                                                    \
    do {                                                                       \
        cudaError_t __err = cudaGetLastError();                                \
        if (__err != cudaSuccess) {                                            \
            std::fprintf(stderr,                                               \
                         "[CUDA KERNEL ERROR] %s:%d\n"                        \
                         "  code: %d (%s)\n",                                 \
                         __FILE__, __LINE__,                                   \
                         static_cast<int>(__err),                              \
                         cudaGetErrorString(__err));                           \
            std::abort();                                                      \
        }                                                                      \
    } while (0)
