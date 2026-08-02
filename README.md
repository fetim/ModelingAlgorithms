# ModelingAlgorithms: Seismic Wave Propagation Suite

[![Language](https://img.shields.io/badge/Language-C%20%7C%20Fortran%20%7C%20Python%20%7C%20C%2B%2B20-blue.svg)](file:///home/timoteo/ModelingAlgorithms)
[![Acceleration](https://img.shields.io/badge/Parallel-OpenMP%20%7C%20OpenACC%20%7C%20CUDA-green.svg)](file:///home/timoteo/ModelingAlgorithms)

A high-performance repository dedicated to **2D Acoustic Seismic Wavefield Modeling** using finite-difference methods across multiple programming languages and parallel computing paradigms.

GPU acceleration via **OpenACC** achieves up to a **98% reduction in computation time** compared to traditional serial CPU implementations.
GPU acceleration via **CUDA** achieves optimal performance on NVIDIA architectures, while the new **C++20 engine** provides a modular, type-safe, and RAII-managed framework for high-fidelity simulations.

---

## 📋 Table of Contents
- [Overview](#overview)
- [Repository Structure](#repository-structure)
- [C++20 / CUDA Engine (Active Development)](#️-c20--cuda-engine-active-development)
  - [Architecture](#architecture)
  - [Inputs Directory](#-inputs-directory)
  - [Numerical Scheme](#numerical-scheme)
  - [Build & Run](#build--run)
  - [GPU Profiling](#gpu-profiling)
- [Legacy Implementations](#legacy-implementations)
  - [C Implementations](#c-implementations)
  - [Fortran Implementations](#fortran-implementations)
  - [Python Solvers & CUDA](#python-solvers--cuda)
  - [Miscellaneous Utilities](#miscellaneous-prepost-processing-utilities)
- [Legacy Configuration & Parameters](#️-legacy-configuration--parameters)
- [Result Visualization](#-result-visualization)
- [Project Roadmap](#-project-roadmap)

---

## 🔍 Overview

Seismic wave modeling simulates the propagation of acoustic waves through heterogeneous subsurface geological media. This repository contains implementations of 2D acoustic wave solvers utilizing spatial finite-difference operators, absorbing boundary conditions, and Ricker source wavelets.

The project serves both as a benchmarking suite comparing execution efficiency (Serial vs. OpenMP vs. OpenACC/CUDA) and as a foundation for next-generation seismic imaging (RTM) and inversion (FWI) algorithms.

---

## 📁 Repository Structure

```text
ModelingAlgorithms/
│
├── 🆕 C++20 / CUDA Engine (active development)
├── CMakeLists.txt             # CMake build system (C++20 + CUDA multi-arch)
├── include/
│   ├── core/
│   │   └── grid2d.hpp         # RAII Grid2D<T> — host & device memory manager
│   ├── solvers/
│   │   └── acoustic_kernel.hpp  # Pure C++ interface (no CUDA types exposed)
│   └── utils/
│       └── cuda_utils.hpp     # CUDA_CHECK / CUDA_CHECK_KERNEL macros
├── src/
│   ├── main.cpp               # Entry point: CFL check, Ricker source, time loop
│   └── solvers/cuda/
│       └── acoustic_kernel.cu # FD 8th-order kernel + __constant__ coefficients
├── inputs/                    # 🆕 Simulation inputs (see section below)
│   ├── parameters/
│   │   └── modeling_params.dat   # Grid, time, source, stencil settings
│   ├── models/
│   │   └── README.md             # Convention for Vp, Vs, density binary files
│   └── acquisition/
│       └── geometry_2d.dat       # Shot/receiver positions and survey layout
├── build/                     # CMake build artifacts (auto-generated)
│   └── bin/
│       └── seismic_sim        # Compiled executable
│
├── 📦 Legacy Implementations
├── C/                         # C (Serial, OpenMP, OpenACC)
├── fortran/                   # Fortran 90 (Serial, OpenMP, OpenACC)
├── python/                    # Python solvers + CuPy / Numba CUDA kernels
├── miscellaneous/             # Geophysical pre/post-processing utilities
├── parameters/                # Legacy .dat parameter files
│
├── CONTEXT.md                 # Architecture guidelines for C++20/CUDA engine
├── SPEC.md                    # Mathematical & physical specification
├── Makefile                   # Legacy master Makefile (C & Fortran)
└── Makefile.inc               # Compiler flags for legacy builds
```

---

## ⚙️ C++20 / CUDA Engine (Active Development)

### Architecture

The new engine follows the modular structure defined in [CONTEXT.md](file:///home/timoteo/ModelingAlgorithms/CONTEXT.md):

| Component | File | Responsibility |
|---|---|---|
| RAII Memory | [grid2d.hpp](file:///home/timoteo/ModelingAlgorithms/include/core/grid2d.hpp) | Templated `Grid2D<T>` managing pinned host + device buffers |
| Error Handling | [cuda_utils.hpp](file:///home/timoteo/ModelingAlgorithms/include/utils/cuda_utils.hpp) | `CUDA_CHECK()` and `CUDA_CHECK_KERNEL()` macros |
| Solver Interface | [acoustic_kernel.hpp](file:///home/timoteo/ModelingAlgorithms/include/solvers/acoustic_kernel.hpp) | Pure C++ API — no CUDA headers exposed to `.cpp` files |
| CUDA Kernel | [acoustic_kernel.cu](file:///home/timoteo/ModelingAlgorithms/src/solvers/cuda/acoustic_kernel.cu) | 8th-order FD stencil, `__constant__` memory, coalesced access |
| Entry Point | [main.cpp](file:///home/timoteo/ModelingAlgorithms/src/main.cpp) | Grid setup, CFL validation, Ricker source, time loop |

**GPU targets** (compiled simultaneously):

| GPU | Architecture | Compute Capability |
|---|---|---|
| GTX 1050 Ti | Pascal | SM 6.1 |
| RTX 4000 | Turing / Ada | SM 7.5 / 8.9 |
| H100 | Hopper | SM 9.0 |

**Precision**: `float` (FP32) by default. Switch to `double` (FP64) via `Grid2D<double>` for H100 runs — no kernel rewrites needed (templates).

---

### 📂 Inputs Directory

All simulation inputs are organized under [`inputs/`](file:///home/timoteo/ModelingAlgorithms/inputs/):

#### `inputs/parameters/modeling_params.dat`
Central configuration file for the C++20/CUDA engine:

```text
# Grid
250       # Nx         - Grid points in X (horizontal)
250       # Nz         - Grid points in Z (depth)
10.0      # dx         - Horizontal spacing [m]
10.0      # dz         - Vertical spacing [m]

# Time
200       # Nt         - Number of time steps
0.0       # dt         - Time step [s] (0.0 = auto via CFL)

# Source
30.0      # f_peak     - Ricker peak frequency [Hz]
125       # sx         - Source X position [grid index]
125       # sz         - Source Z position [grid index]

# Stencil
8         # fd_order   - Spatial FD order (4 or 8)
0.25      # cfl_factor - CFL stability factor (γ = 0.25 for 8th-order)

# Output
1         # snap_interval  - Snapshot every N steps (0 = off)
outputs/  # output_dir     - Binary output directory
```

#### `inputs/models/`
Binary property model files (FP32, raw, `idx = x + z * Nx`):

| File | Property | Units |
|---|---|---|
| `vp_model.bin` | P-wave velocity | m/s |
| `vs_model.bin` | S-wave velocity *(elastic phase)* | m/s |
| `rho_model.bin` | Density *(elastic phase)* | kg/m³ |

Generate synthetic models with scripts in [`miscellaneous/`](file:///home/timoteo/ModelingAlgorithms/miscellaneous/).

#### `inputs/acquisition/geometry_2d.dat`
Shot and receiver layout for multi-shot surveys:

```text
3         # n_shots    - Total number of shots
0         # sx_start   - First shot X [grid index]
124       # sx_end     - Last shot X  [grid index]
62        # sx_step    - Shot spacing [grid points]
5         # sz_fixed   - Shot depth   [grid index]

0         # rx_start   - First receiver X
249       # rx_end     - Last receiver X
1         # rx_step    - Receiver spacing [grid points]
2         # rz_fixed   - Receiver depth   [grid index]

fixed_spread  # acq_type - fixed_spread | moving_spread | crosswell
```

---

### Numerical Scheme

Based on [SPEC.md](file:///home/timoteo/ModelingAlgorithms/SPEC.md):

**Wave equation (constant density):**
$$\frac{1}{c^2} \frac{\partial^2 p}{\partial t^2} = \frac{\partial^2 p}{\partial x^2} + \frac{\partial^2 p}{\partial z^2} + s(x,z,t)$$

**Time update (leapfrog, 2nd-order):**
$$p^{n+1}_{i,j} = 2p^n_{i,j} - p^{n-1}_{i,j} + c_{i,j}^2 \Delta t^2 \left[\nabla^2_8 p^n_{i,j} + s^n_{i,j} \right]$$

**Spatial stencil:** 8th-order centered FD (Fornberg coefficients stored in `__constant__` memory).

**CFL stability** (γ = 0.25 for 8th-order space / 2nd-order time):
$$\Delta t \le \gamma \cdot \frac{\min(\Delta x, \Delta z)}{v_{\max}}, \quad \gamma \approx 0.25$$

**Dispersion criterion** (≥ 10 points per minimum wavelength):
$$\min(\Delta x, \Delta z) \le \frac{v_{\min}}{10 \cdot f_{\max}}$$

**Memory layout** (`X` = fast index, coalesced GPU access):
```
idx = x + z * Nx
```

---

### Build & Run

> **Requirements:** CMake ≥ 3.22, CUDA Toolkit 12.x, GCC with C++20 support, WSL2 Ubuntu/Debian.

```bash
# 1. Configure (Release mode)
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release

# 2. Compile (all CPU cores)
cmake --build build -j$(nproc)

# 3. Run simulation
./build/bin/seismic_sim
```

**Expected terminal output:**
```
======================================================
  2D Acoustic Wave Propagator – Homogeneous Prototype
======================================================
  Grid         : 250 × 250 points
  Spacing      : dx=10.0 m,  dz=10.0 m
  Velocity     : 2000.0 m/s (homogeneous)
  dt (CFL 90%) : 0.001125 s
  Time steps   : 200
  Source       : Ricker @ (125, 125), f_peak=30.0 Hz

  [OK] CFL condition satisfied.
  [OK] FD stencil coefficients uploaded to __constant__ memory.
  ...
  [OK] All GPU and CPU buffers released by RAII destructors.
======================================================
  Simulation finished successfully.
======================================================
```

---

### GPU Profiling

```bash
# Timeline profiling (Nsight Systems)
nsys profile --stats=true ./build/bin/seismic_sim

# Kernel-level analysis (Nsight Compute)
ncu --target-processes all ./build/bin/seismic_sim
```

---

## Legacy Implementations

### C Implementations (`/C`)
- **[C/serial](file:///home/timoteo/ModelingAlgorithms/C/serial)**: Baseline 2D acoustic solver — 2nd-order time, 4th-order space FD.
- **[C/openmp](file:///home/timoteo/ModelingAlgorithms/C/openmp)**: Multi-threaded CPU implementation via OpenMP pragma loops.
- **[C/openacc](file:///home/timoteo/ModelingAlgorithms/C/openacc)**: GPU offload via OpenACC (≈98% speedup over serial).

### Fortran Implementations (`/fortran`)
- **[fortran/serial](file:///home/timoteo/ModelingAlgorithms/fortran/serial)**: Fortran 90, array-optimized serial solver.
- **[fortran/openmp](file:///home/timoteo/ModelingAlgorithms/fortran/openmp)**: OpenMP multi-threaded Fortran solver.
- **[fortran/openacc](file:///home/timoteo/ModelingAlgorithms/fortran/openacc)**: GPU-accelerated Fortran (`pgfortran` / `nvfortran`).

**Compile all legacy targets:**
```bash
make          # C + Fortran (serial, OpenMP, OpenACC)
make clean    # Remove build artifacts
```

**Run a specific solver:**
```bash
cd C/serial && make && make run
cd fortran/openmp && make && make run
```

### Python Solvers & CUDA (`/python`)
- **[SeismicModeling2D.py](file:///home/timoteo/ModelingAlgorithms/python/SeismicModeling2D.py)**: OO `wavefield` class — CFL check, source injection, snapshots.
- **[solvers.py](file:///home/timoteo/ModelingAlgorithms/python/solvers.py)**: Vectorized Laplacian, Ricker wavelet, velocity model builders, CUDA wrappers.
- **[CUDA_Kernels.py](file:///home/timoteo/ModelingAlgorithms/python/CUDA_Kernels.py)**: Low-level CUDA C kernels executed via CuPy / Numba JIT.

```bash
# Requires: numpy, numba, matplotlib, cupy (optional)
python3 python/SeismicModeling2D.py
```

### Miscellaneous Pre/Post-Processing Utilities
- **Velocity model generators**: layered models, horizon-based models, smooth gradients.
- **Elastic parameters**: derive Vp, Vs, density for elastic phase.
- **QC & analysis**: grid interpolation (`bilinearInterpolation.py`), wavefield validation.

---

## ⚙️ Legacy Configuration & Parameters

Legacy C/Fortran solvers read [`parameters/2D_acoustic_modeling.dat`](file:///home/timoteo/ModelingAlgorithms/parameters/2D_acoustic_modeling.dat):

```text
300    # Nx       - Number of horizontal grid points
200    # Nz       - Number of vertical grid points
10     # dx       - Horizontal grid spacing (m)
10     # dz       - Vertical grid spacing (m)
2001   # Nt       - Number of time steps
1.0e-3 # dt      - Time sampling interval (s)
3      # Nshot   - Number of shot records
30     # x_step  - Shot spacing (grid points)
```

> For the C++20/CUDA engine, use [`inputs/parameters/modeling_params.dat`](file:///home/timoteo/ModelingAlgorithms/inputs/parameters/modeling_params.dat) instead.

---

## 📊 Result Visualization

Binary output files (`seismogram.bin`, `snapshots.bin`) are visualized with **Seismic Unix**:

```bash
# Seismogram
ximage n1=Nt < seismogram.bin perc=99 &

# Wavefield snapshots (movie)
xmovie n1=Nz n2=Nx loop=1 sleep=1 < snapshots.bin &
```

---

## 🚀 Project Roadmap

| Phase | Status | Description |
|---|---|---|
| **2D Acoustic (Homogeneous)** | ✅ Operational | 8th-order FD, Ricker source, CUDA multi-arch |
| **2D Acoustic + CPML** | 🔄 Planned | Convolutional PML absorbing boundaries |
| **3D Acoustic** | 🔄 Planned | 3D grid, 3D stencil, multi-GPU |
| **Elastic Wave** | 🔄 Planned | P + S waves, stress-velocity formulation |
| **RTM** | 🔄 Planned | Reverse Time Migration imaging |
| **FWI** | 🔄 Planned | Full Waveform Inversion |

### Core Architectural Standards
- **Memory layout**: `idx = x + z * Nx` — `X` is the fast dimension for GPU thread coalescing.
- **Stability**: CFL guard (γ = 0.25 for 8th-order) enforced before every time loop.
- **RAII**: All device/host buffers managed by `Grid2D<T>`; zero manual `cudaFree` in application code.
- **Templates**: `Grid2D<T = float>` — switch to `double` for H100 FP64 runs without rewriting kernels.
- **No allocations in loop**: All `cudaMalloc` calls happen at initialization time.

