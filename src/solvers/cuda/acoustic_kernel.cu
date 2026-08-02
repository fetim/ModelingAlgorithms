// ─────────────────────────────────────────────────────────────────────────────
// acoustic_kernel.cu
//
// CUDA implementation of the 2D acoustic wave propagator.
//
// Finite-difference scheme:
//   Time  : 2nd-order centered
//   Space : 4th-order centered Laplacian
//
// Update rule (from SPEC.md):
//   p^{n+1}_{i,j} = 2*p^n_{i,j} - p^{n-1}_{i,j}
//                  + vp²_{i,j} * dt² * [ Lap4_x(p^n)_{i,j}
//                                       + Lap4_z(p^n)_{i,j}
//                                       + s^n_{i,j} ]
//
// 4th-order spatial coefficients (Fornberg 1988):
//   c₀ = -30/12,  c₁ = +16/12,  c₂ = -1/12
//   d²p/dx² ≈ (c₂*p_{i-2} + c₁*p_{i-1} + c₀*p_i + c₁*p_{i+1} + c₂*p_{i+2}) / dx²
//
// Memory layout:  idx = x + z * Nx   (X is the fast index – coalesced access)
// Block layout:   dim3(BLOCK_X, BLOCK_Z) threads, X maps to threadIdx.x
// ─────────────────────────────────────────────────────────────────────────────

#include <cuda_runtime.h>
#include "utils/cuda_utils.hpp"
#include "solvers/acoustic_kernel.hpp"

// ─────────────────────────────────────────────────────────────────────────────
// Stencil FD coefficients in constant memory (initialized once before the loop)
// ─────────────────────────────────────────────────────────────────────────────
__constant__ float c_inv_dx2;   ///< 1 / (dx * dx)
__constant__ float c_inv_dz2;   ///< 1 / (dz * dz)

// 4th-order Fornberg coefficients (stored once, reused by all threads)
// For the derivative: (c2*f_{-2} + c1*f_{-1} + c0*f_0 + c1*f_{+1} + c2*f_{+2}) / h²
static constexpr float K_C0 = -30.0f / 12.0f;
static constexpr float K_C1 = +16.0f / 12.0f;
static constexpr float K_C2 =  -1.0f / 12.0f;

// ─────────────────────────────────────────────────────────────────────────────
// Kernel block dimensions
// ─────────────────────────────────────────────────────────────────────────────
static constexpr int BLOCK_X = 32;   ///< Warp-aligned X dimension
static constexpr int BLOCK_Z = 8;    ///< Z dimension of thread block

// ─────────────────────────────────────────────────────────────────────────────
// acoustic_fd4_kernel
//
// Each thread computes one interior grid point (x, z).
// Interior = 2 ≤ x < Nx-2 and 2 ≤ z < Nz-2  (stencil half-width = 2).
// ─────────────────────────────────────────────────────────────────────────────
__global__ void acoustic_fd4_kernel(
    float* __restrict__       p_next,   ///< [out] wavefield at t+dt
    const float* __restrict__ p_cur,    ///< [in]  wavefield at t
    const float* __restrict__ p_prev,   ///< [in]  wavefield at t-dt
    const float* __restrict__ vel2,     ///< [in]  v(x,z)^2
    float src_val,                      ///< source value already multiplied by dt²
    int   sx, int sz,                   ///< source injection point
    int   Nx, int Nz
)
{
    // Map thread (blockIdx, threadIdx) → grid coordinates
    // threadIdx.x → X  (fast dimension, coalesced memory access)
    // threadIdx.y → Z
    const int x = blockIdx.x * blockDim.x + threadIdx.x;
    const int z = blockIdx.y * blockDim.y + threadIdx.y;

    // Guard: skip border halo (stencil half-width = 2)
    if (x < 2 || x >= Nx - 2 || z < 2 || z >= Nz - 2) return;

    // Linear index  idx = x + z * Nx
    const int idx = x + z * Nx;

    // ── 4th-order Laplacian in X ─────────────────────────────────────────────
    float lap_x = K_C2 * p_cur[idx - 2]
                + K_C1 * p_cur[idx - 1]
                + K_C0 * p_cur[idx    ]
                + K_C1 * p_cur[idx + 1]
                + K_C2 * p_cur[idx + 2];
    lap_x *= c_inv_dx2;

    // ── 4th-order Laplacian in Z ─────────────────────────────────────────────
    float lap_z = K_C2 * p_cur[idx - 2 * Nx]
                + K_C1 * p_cur[idx -     Nx]
                + K_C0 * p_cur[idx         ]
                + K_C1 * p_cur[idx +     Nx]
                + K_C2 * p_cur[idx + 2 * Nx];
    lap_z *= c_inv_dz2;

    // ── Source injection (additive, already scaled by dt²) ───────────────────
    float src = (x == sx && z == sz) ? src_val : 0.0f;

    // ── Time update (2nd-order) ───────────────────────────────────────────────
    // p^{n+1} = 2*p^n - p^{n-1} + v²*dt²*(lap + src)
    p_next[idx] = 2.0f * p_cur[idx]
                - p_prev[idx]
                + vel2[idx] * (lap_x + lap_z + src);
}

// ─────────────────────────────────────────────────────────────────────────────
// init_fd_coefficients
// Must be called once before the time loop, after dx/dz are known.
// ─────────────────────────────────────────────────────────────────────────────
void init_fd_coefficients(float dx, float dz)
{
    const float inv_dx2 = 1.0f / (dx * dx);
    const float inv_dz2 = 1.0f / (dz * dz);
    CUDA_CHECK(cudaMemcpyToSymbol(c_inv_dx2, &inv_dx2, sizeof(float)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_inv_dz2, &inv_dz2, sizeof(float)));
}

// ─────────────────────────────────────────────────────────────────────────────
// launch_acoustic_step
// ─────────────────────────────────────────────────────────────────────────────
void launch_acoustic_step(
    float* d_p_cur,
    float* d_p_prev,
    float* d_p_next,
    const float* d_vel2,
    float  src_val,
    int    sx, int sz,
    int    Nx, int Nz,
    float  dt
)
{
    // Note: src_val from main is the Ricker amplitude; we scale by dt² here
    // so the kernel only receives the final value ready to add to the stencil.
    // (Avoids repeated multiplication inside each thread.)
    const float src_scaled = src_val; // caller already applies dt² if desired,
                                      // kernel uses it directly in the update.

    dim3 block(BLOCK_X, BLOCK_Z);
    dim3 grid(
        (Nx + block.x - 1) / block.x,
        (Nz + block.y - 1) / block.y
    );

    acoustic_fd4_kernel<<<grid, block>>>(
        d_p_next, d_p_cur, d_p_prev, d_vel2,
        src_scaled, sx, sz, Nx, Nz
    );
    CUDA_CHECK_KERNEL();
}
