// ─────────────────────────────────────────────────────────────────────────────
// main.cpp
//
// Prototype: 2D Acoustic Wave Propagation – Homogeneous Medium
//
// Setup:
//   Grid    : 250 × 250 points, dx = dz = 10 m
//   Velocity: constant 2000 m/s
//   Source  : Ricker wavelet at the centre of the grid, fcut = 30 Hz
//   Steps   : 200 time steps, dt chosen to satisfy the CFL condition
//
// Memory convention: idx = x + z * Nx   (X is the fast index)
// ─────────────────────────────────────────────────────────────────────────────

#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <string>

#include "core/grid2d.hpp"
#include "solvers/acoustic_kernel.hpp"
#include "utils/cuda_utils.hpp"

// ─────────────────────────────────────────────────────────────────────────────
// Ricker wavelet
//
// Second-derivative of a Gaussian, also called Mexican Hat.
// f_peak : peak frequency [Hz]
// t      : current time   [s]
// Returns the source amplitude at time t.
// ─────────────────────────────────────────────────────────────────────────────
[[nodiscard]] inline float ricker(float t, float f_peak) noexcept
{
    constexpr float PI = 3.14159265358979323846f;
    const float tau = PI * f_peak * (t - 1.0f / f_peak);  // shifted peak
    const float tau2 = tau * tau;
    return (1.0f - 2.0f * tau2) * std::exp(-tau2);
}

// ─────────────────────────────────────────────────────────────────────────────
// CFL check
//
// Stability criterion for 4th-order space / 2nd-order time FD:
//   dt ≤ γ * min(dx, dz) / v_max
//   γ ≈ 0.606  (SPEC.md §3.1)
// ─────────────────────────────────────────────────────────────────────────────
[[nodiscard]] bool check_cfl(float dt, float dx, float dz, float v_max) noexcept
{
    constexpr float GAMMA = 0.606f;
    const float dt_max = GAMMA * std::min(dx, dz) / v_max;
    if (dt > dt_max) {
        std::cerr << "[CFL VIOLATION] dt=" << dt << " s > dt_max=" << dt_max
                  << " s.  Reduce dt or increase grid spacing.\n";
        return false;
    }
    return true;
}

// ─────────────────────────────────────────────────────────────────────────────
// main
// ─────────────────────────────────────────────────────────────────────────────
int main()
{
    std::cout << "======================================================\n";
    std::cout << "  2D Acoustic Wave Propagator – Homogeneous Prototype \n";
    std::cout << "======================================================\n\n";

    // ── Simulation parameters ─────────────────────────────────────────────────
    constexpr int   Nx     = 250;       // grid points in X
    constexpr int   Nz     = 250;       // grid points in Z
    constexpr float dx     = 10.0f;     // spatial step [m]
    constexpr float dz     = 10.0f;     // spatial step [m]
    constexpr float v0     = 2000.0f;   // homogeneous velocity [m/s]
    constexpr float f_peak = 30.0f;     // Ricker peak frequency [Hz]
    constexpr int   Nt     = 200;       // number of time steps

    // Compute dt: use 90% of the CFL stability limit
    constexpr float GAMMA  = 0.606f;
    const float dt = 0.90f * GAMMA * std::min(dx, dz) / v0;

    // Source at the centre of the grid
    constexpr int sx = Nx / 2;
    constexpr int sz = Nz / 2;

    // ── Print parameters ──────────────────────────────────────────────────────
    std::cout << std::fixed << std::setprecision(6);
    std::cout << "  Grid         : " << Nx << " × " << Nz << " points\n";
    std::cout << "  Spacing      : dx=" << dx << " m,  dz=" << dz << " m\n";
    std::cout << "  Velocity     : " << v0 << " m/s (homogeneous)\n";
    std::cout << "  dt (CFL 90%) : " << dt << " s\n";
    std::cout << "  Time steps   : " << Nt << "\n";
    std::cout << "  Source       : Ricker @ (" << sx << ", " << sz
              << "), f_peak=" << f_peak << " Hz\n\n";

    // ── CFL validation ────────────────────────────────────────────────────────
    if (!check_cfl(dt, dx, dz, v0)) return EXIT_FAILURE;
    std::cout << "  [OK] CFL condition satisfied.\n\n";

    // ── Wavefields (RAII) ─────────────────────────────────────────────────────
    // Three wavefields needed for the leapfrog scheme:
    //   p_cur  → p^n
    //   p_prev → p^{n-1}
    //   p_next → p^{n+1}  (output of each step, then rotated)
    Grid2D<float> p_cur (Nx, Nz, "p_cur");   // Note: constructor order is (name, Nx, Nz)
    Grid2D<float> p_prev(Nx, Nz, "p_prev");
    Grid2D<float> p_next(Nx, Nz, "p_next");

    // Velocity-squared field: v²(x,z) [m²/s²]
    Grid2D<float> vel2  (Nx, Nz, "vel2");

    // Fill host velocity-squared field
    const float v2 = v0 * v0;
    std::fill(vel2.h_data, vel2.h_data + vel2.size, v2);
    vel2.copy_to_device();

    // ── Initialise FD coefficients in constant memory ─────────────────────────
    init_fd_coefficients(dx, dz);
    std::cout << "  [OK] FD stencil coefficients uploaded to __constant__ memory.\n\n";

    // ── Time loop ─────────────────────────────────────────────────────────────
    std::cout << "  Running time loop...\n";
    std::cout << "  Step    Time [ms]   Ricker Amplitude\n";
    std::cout << "  ------  ----------  ----------------\n";

    for (int it = 0; it < Nt; ++it) {
        const float t = it * dt;                  // current physical time [s]
        const float rick = ricker(t, f_peak);     // source amplitude
        // Scale source by dt² so the kernel directly adds to the update equation
        const float src_scaled = rick * dt * dt;

        // Launch one propagation step
        launch_acoustic_step(
            p_cur.d_data,
            p_prev.d_data,
            p_next.d_data,
            vel2.d_data,
            src_scaled,
            sx, sz,
            Nx, Nz,
            dt
        );

        // Print progress every 20 steps
        if (it % 20 == 0 || it == Nt - 1) {
            std::cout << "  " << std::setw(6) << it
                      << "  " << std::setw(10) << std::fixed << std::setprecision(3)
                      << t * 1000.0f         // convert to ms
                      << "  " << std::setw(16) << std::scientific << std::setprecision(4)
                      << rick << "\n";
        }

        // ── Rotate wavefields (pointer swap via device memcpy) ─────────────
        // p_prev ← p_cur
        // p_cur  ← p_next
        // (No new allocation – buffers are fixed. This is the leapfrog rotation.)
        CUDA_CHECK(cudaMemcpy(p_prev.d_data, p_cur.d_data,
                              p_cur.size * sizeof(float),
                              cudaMemcpyDeviceToDevice));
        CUDA_CHECK(cudaMemcpy(p_cur.d_data, p_next.d_data,
                              p_next.size * sizeof(float),
                              cudaMemcpyDeviceToDevice));
    }

    // Synchronise device before exiting (ensures all kernel work is done)
    CUDA_CHECK(cudaDeviceSynchronize());

    std::cout << "\n  [OK] Time loop completed. " << Nt << " steps propagated.\n";

    // ── Grid2D RAII destructors free host & device memory automatically ───────
    // (Grid2D destructor calls cudaFree + cudaFreeHost)

    std::cout << "\n  [OK] All GPU and CPU buffers released by RAII destructors.\n";
    std::cout << "======================================================\n";
    std::cout << "  Simulation finished successfully.\n";
    std::cout << "======================================================\n";

    return EXIT_SUCCESS;
}
