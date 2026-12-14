#pragma once

// ─────────────────────────────────────────────────────────────────────────────
// acoustic_kernel.hpp
//
// Pure C++ interface for the 2D acoustic wave CUDA propagator.
// No CUDA types are exposed here; this header is safe to include from any
// .cpp translation unit.
//
// Stencil: 2nd-order time / 4th-order space centered finite differences.
//
// Wave equation (constant density):
//   p^{n+1} = 2*p^n - p^{n-1} + vp^2 * dt^2 * (Lap4(p^n) + src^n)
//
// where Lap4 is the 4th-order Laplacian:
//   d²p/dx² ≈ (-p_{i-2} + 16*p_{i-1} - 30*p_i + 16*p_{i+1} - p_{i+2}) / (12*dx²)
// ─────────────────────────────────────────────────────────────────────────────

// Stencil FD coefficients stored in __constant__ memory (defined in .cu)
// are initialized once via this function.
void init_fd_coefficients(float dx, float dz);

// ─────────────────────────────────────────────────────────────────────────────
// launch_acoustic_step
//
// Launches the FD propagation kernel for one time step.
//
// Parameters:
//   d_p_cur   — device pointer: current wavefield  p^n      [Nx*Nz]
//   d_p_prev  — device pointer: previous wavefield p^{n-1}  [Nx*Nz]
//   d_p_next  — device pointer: output wavefield   p^{n+1}  [Nx*Nz]
//   d_vel2    — device pointer: squared velocity   v^2      [Nx*Nz]
//   src_val   — source amplitude at current time step (Ricker value * dt^2)
//   sx, sz    — source grid indices (injection point)
//   Nx, Nz    — grid dimensions
//   dt        — time step [s]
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
);
