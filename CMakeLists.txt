cmake_minimum_required(VERSION 3.22)

project(seismic_sim
    VERSION 1.0.0
    DESCRIPTION "High-Performance 2D Acoustic Wave Propagation Simulator"
    LANGUAGES CXX CUDA
)

# ─────────────────────────────────────────────────────────────
# Compiler standards
# ─────────────────────────────────────────────────────────────
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_CUDA_STANDARD 20)
set(CMAKE_CUDA_STANDARD_REQUIRED ON)

# ─────────────────────────────────────────────────────────────
# GPU Target Architectures
# GTX 1050 Ti (Pascal 6.1) | RTX 4000 Ada (8.9) | H100 (9.0)
# Turing 7.5 included for RTX 4000 series compatibility
# ─────────────────────────────────────────────────────────────
set(CMAKE_CUDA_ARCHITECTURES "61;75;89;90")

# ─────────────────────────────────────────────────────────────
# Compiler flags
# ─────────────────────────────────────────────────────────────
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    set(CMAKE_CXX_FLAGS_RELEASE "-O3 -march=native")
    set(CMAKE_CUDA_FLAGS_RELEASE "-O3 --use_fast_math")
endif()

# Enables nvcc to use host lambdas and constexpr inside device code
set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} --extended-lambda --expt-relaxed-constexpr")

# ─────────────────────────────────────────────────────────────
# Source files
# ─────────────────────────────────────────────────────────────
set(SOURCES
    src/main.cpp
    src/solvers/cuda/acoustic_kernel.cu
)

# ─────────────────────────────────────────────────────────────
# Executable target
# ─────────────────────────────────────────────────────────────
add_executable(seismic_sim ${SOURCES})

# Set output directory to build/bin/
set_target_properties(seismic_sim PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin"
)

# Allow device code to be linked across .cu files (separable compilation)
set_target_properties(seismic_sim PROPERTIES
    CUDA_SEPARABLE_COMPILATION ON
)

target_include_directories(seismic_sim PRIVATE ${CMAKE_SOURCE_DIR}/include)

target_link_libraries(seismic_sim PRIVATE
    cudart
)
