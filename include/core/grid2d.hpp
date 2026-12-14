#pragma once

#include <cstddef>
#include <stdexcept>
#include <string>
#include <cuda_runtime.h>
#include "utils/cuda_utils.hpp"

// ─────────────────────────────────────────────────────────────────────────────
// Grid2D<T>
//
// RAII class for a 2D scalar field stored as a flattened 1D contiguous vector.
//
// Memory layout (X is the fast dimension for GPU coalescing):
//   idx = x + z * Nx
//
// where:
//   x  ∈ [0, Nx)  — horizontal index (fast: contiguous in memory)
//   z  ∈ [0, Nz)  — vertical/depth index (slow)
//
// Template parameter T defaults to float (FP32) for GTX/RTX performance.
// Switch to double (FP64) for H100 double-precision runs.
// ─────────────────────────────────────────────────────────────────────────────
template <typename T = float>
class Grid2D {
public:
    // ── Dimensions ──────────────────────────────────────────────────────────
    const int Nx;   ///< Number of grid points in X (horizontal)
    const int Nz;   ///< Number of grid points in Z (vertical/depth)
    const int size; ///< Total elements = Nx * Nz

    // ── Host pointer (pinned or regular heap) ────────────────────────────────
    T* h_data = nullptr;

    // ── Device pointer ───────────────────────────────────────────────────────
    T* d_data = nullptr;

    // ─────────────────────────────────────────────────────────────────────────
    // Constructor: allocates both host and device buffers and zeroes them.
    // ─────────────────────────────────────────────────────────────────────────
    Grid2D(int nx, int nz, const std::string& name = "unnamed")
        : Nx(nx), Nz(nz), size(nx * nz), name_(name)
    {
        if (nx <= 0 || nz <= 0)
            throw std::invalid_argument("Grid2D: dimensions must be positive.");

        // Host allocation (page-locked for fast H↔D transfers)
        CUDA_CHECK(cudaMallocHost(&h_data, size * sizeof(T)));

        // Device allocation
        CUDA_CHECK(cudaMalloc(&d_data, size * sizeof(T)));

        // Zero both buffers
        std::fill(h_data, h_data + size, T{0});
        CUDA_CHECK(cudaMemset(d_data, 0, size * sizeof(T)));
    }

    // ─────────────────────────────────────────────────────────────────────────
    // Destructor: releases device and host memory.
    // ─────────────────────────────────────────────────────────────────────────
    ~Grid2D() { free(); }

    // Disable copy (RAII – ownership is unique)
    Grid2D(const Grid2D&)            = delete;
    Grid2D& operator=(const Grid2D&) = delete;

    // Enable move
    Grid2D(Grid2D&& other) noexcept
        : Nx(other.Nx), Nz(other.Nz), size(other.size),
          h_data(other.h_data), d_data(other.d_data), name_(std::move(other.name_))
    {
        other.h_data = nullptr;
        other.d_data = nullptr;
    }

    // ─────────────────────────────────────────────────────────────────────────
    // Index helper: returns linear index for point (x, z).
    //   idx = x + z * Nx    (X is the fast/innermost dimension)
    // ─────────────────────────────────────────────────────────────────────────
    [[nodiscard]] inline int idx(int x, int z) const noexcept {
        return x + z * Nx;
    }

    // ─────────────────────────────────────────────────────────────────────────
    // Host ↔ Device transfers
    // ─────────────────────────────────────────────────────────────────────────
    void copy_to_device() const {
        CUDA_CHECK(cudaMemcpy(d_data, h_data, size * sizeof(T), cudaMemcpyHostToDevice));
    }

    void copy_to_host() {
        CUDA_CHECK(cudaMemcpy(h_data, d_data, size * sizeof(T), cudaMemcpyDeviceToHost));
    }

    // ─────────────────────────────────────────────────────────────────────────
    // Explicit release (also called by destructor)
    // ─────────────────────────────────────────────────────────────────────────
    void free() noexcept {
        if (d_data) {
            cudaFree(d_data);
            d_data = nullptr;
        }
        if (h_data) {
            cudaFreeHost(h_data);
            h_data = nullptr;
        }
    }

    [[nodiscard]] const std::string& get_name() const noexcept { return name_; }

private:
    std::string name_;
};
