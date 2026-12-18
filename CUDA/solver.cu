#include "solver.cuh"
#include <cmath>
#include <cstdio>
#include <vector>
#include <iostream>
#include <iomanip>

// Finite-difference stencil parameters
inline constexpr int FD_RADIUS = 4;
inline constexpr float C1 = 1225.0f / 1024.0f;
inline constexpr float C2 = -245.0f / 3072.0f;
inline constexpr float C3 = 49.0f / 5120.0f;
inline constexpr float C4 = -5.0f / 7168.0f;

#define CUDA_CHECK(call) \
    do { \
        cudaError_t err = call; \
        if (err != cudaSuccess) { \
            fprintf(stderr, "CUDA error at %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
            exit(EXIT_FAILURE); \
        } \
    } while (0)

// --- CUDA Kernels ---
// Forward staggered grid derivative  along stride s : f'[i + 1/2] 
__device__ __forceinline__ float fd8_fwd(const float* __restrict__ f, int idx, int s)
{ // s = 1 -> d/dx; s = nx -> d/dz;
    return C1 * (f[idx + s]     - f[idx]) + 
           C2 * (f[idx + 2 * s] - f[idx - s]) +
           C3 * (f[idx + 3 * s] - f[idx - 2 * s]) +
           C4 * (f[idx + 4 * s] - f[idx - 3 * s]);
           
}

// Backward staggered grid derivative along stride s : f'[i - 1/2]
__device__ __forceinline__ float fd8_bwd(const float* __restrict__ f, int idx, int s)
{// s = 1 -> d/dx; s = nx -> d/dz;
    return C1 * (f[idx]         - f[idx - s]) + 
           C2 * (f[idx + s]     - f[idx - 2 * s]) + 
           C3 * (f[idx + 2 * s] - f[idx - 3 * s]) + 
           C4 * (f[idx + 3 * s] - f[idx - 4 * s]);
}

__global__ void add_source_pressure_kernel(float *d_txx, float *d_tzz, int idx, float val)
{
    d_txx[idx] += val;
    d_tzz[idx] += val;
}

__global__ void update_velocity_kernel(float *d_vx, float *d_vz, float )
{

}

void print_gpu_info() {
    int device_count = 0;
    cudaError_t err = cudaGetDeviceCount(&device_count);
    if (err != cudaSuccess || device_count == 0) {
        std::cerr << "No CUDA-capable GPU detected: " << cudaGetErrorString(err) << "\n";
        return;
    }

    int device_id = 0;
    cudaGetDevice(&device_id);

    cudaDeviceProp prop;
    cudaGetDeviceProperties(&prop, device_id);

    // Check free and total memory (in bytes)
    size_t free_bytes = 0;
    size_t total_bytes = 0;
    cudaMemGetInfo(&free_bytes, &total_bytes);

    double free_gb  = free_bytes / (1024.0 * 1024.0 * 1024.0);
    double total_gb = total_bytes / (1024.0 * 1024.0 * 1024.0);
    double used_gb  = total_gb - free_gb;

    std::cout << "=== GPU Info ===\n"
              << "Device [" << device_id << "]: " << prop.name << "\n"
              << "Compute Capability: " << prop.major << "." << prop.minor << "\n"
              << "Multiprocessors (SMs): " << prop.multiProcessorCount << "\n"
              << "Max Threads/Block: " << prop.maxThreadsPerBlock << "\n"
              << std::fixed << std::setprecision(2)
              << "Memory Total: " << total_gb << " GB\n"
              << "Memory Used:  " << used_gb  << " GB\n"
              << "Memory Free:  " << free_gb  << " GB\n"
              << "================\n";
}

// --- Class Implementation ---
ElasticSolver2D::~ElasticSolver2D() {
    free_memory();
}

// setup functions
void ElasticSolver2D::initialize() {
    if (is_initialized) 
        free_memory();

    // 1. Grid & Models
    n_elements = static_cast<size_t> (grid.nx * grid.nz);
    
    // 2. Acquisition Geometry
    acq.setup_shot_line(grid.nx/2,grid.nx/2,grid.nz/2,grid.nz/2);
    acq.setup_receiver_line(0,grid.nx,1,1); // inputs in grid points

    // 3. Wavelet
    wavelet.f0 = 15.0f; // central frequency
    wavelet.t0 = 1.2 / wavelet.f0; // Time delay
    wavelet.generate_ricker_wavelet(grid.nt,grid.dt);
 
    // 4. Initialize GPU memory, medium and receiver
    allocate_memory();
    reset_wavefields();
    calculate_properties();
    initialize_receivers();
    
    // 5. Check imported parameters
    show_parameters();

    // 6. Set CUDA ocupanccy
    block_dim = dim3(32,8);
    grid_dim = dim3(
        (grid.nx + block_dim.x - 1) / block_dim.x,
        (grid.nz + block_dim.y - 1) / block_dim.y
    );
    
}

void ElasticSolver2D::allocate_memory() { // allocate wavefield, seismograms and rec index on GPU
    size_t field_bytes = n_elements * sizeof(float);

    // wavefields
    CUDA_CHECK(cudaMalloc(&d_vx,field_bytes));
    CUDA_CHECK(cudaMalloc(&d_vz,field_bytes));
    CUDA_CHECK(cudaMalloc(&d_txx,field_bytes));
    CUDA_CHECK(cudaMalloc(&d_tzz,field_bytes));
    CUDA_CHECK(cudaMalloc(&d_txz,field_bytes));

    // medium properties
    CUDA_CHECK(cudaMalloc(&d_b,field_bytes));
    CUDA_CHECK(cudaMalloc(&d_lambda,field_bytes));
    CUDA_CHECK(cudaMalloc(&d_mu,field_bytes));

    // receivers
    if (acq.n_receivers > 0) {
        size_t rec_bytes = acq.n_receivers * sizeof(int);
        size_t seis_bytes = acq.n_receivers * grid.nt * sizeof(float);

        CUDA_CHECK(cudaMalloc(&d_rx,rec_bytes));
        CUDA_CHECK(cudaMalloc(&d_rz,rec_bytes));
        
        CUDA_CHECK(cudaMalloc(&d_seismogram_p,seis_bytes));
        CUDA_CHECK(cudaMemset(d_seismogram_p,0,seis_bytes));
        
        // CUDA_CHECK(cudaMalloc(&d_seismogram_vx,seis_bytes));// waste a lot memory. change to store seismogram on CPU
        // CUDA_CHECK(cudaMalloc(&d_seismogram_vz,seis_bytes));// waste a lot memory. change to store seismogram on CPU
        
        // CUDA_CHECK(cudaMemset(d_seismogram_vx,0,seis_bytes));
        // CUDA_CHECK(cudaMemset(d_seismogram_vz,0,seis_bytes));
    }
    is_initialized = true;
}

void ElasticSolver2D::calculate_properties() { // calculate properties and copy to GPU
    float *h_b = new float[n_elements];
    float *h_lambda = new float[n_elements];
    float *h_mu = new float[n_elements];
    
    for (size_t i = 0; i < n_elements; ++i) {
        float rho = model.rho; // change after import models
        float vp = model.vp; // change after import models
        float vs = model.vs; // change after import models

        h_b[i] = 1.0f / rho;
        h_lambda[i] = rho * vp * vp;
        h_mu[i] = rho * vs * vs;
    }

    size_t field_bytes = n_elements * sizeof(float);
    CUDA_CHECK(cudaMemcpy(d_b, h_b, field_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_lambda, h_lambda, field_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_mu, h_mu, field_bytes, cudaMemcpyHostToDevice));


    delete[] h_b;
    delete[] h_lambda;
    delete[] h_mu;


}

void ElasticSolver2D::initialize_receivers() { // copy receiver index position to GPU
    if (acq.n_receivers > 0) { 
        size_t rec_bytes = acq.n_receivers * sizeof(int);
        CUDA_CHECK(cudaMemcpy(d_rx,acq.rx.data(),rec_bytes,cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(d_rz,acq.rz.data(),rec_bytes,cudaMemcpyHostToDevice));
    }
}

void ElasticSolver2D::show_parameters() {
    std::cout << " ------ Read Parameters -----  \n";
    std::cout << "\tnx         = "<< grid.nx << "\n";
    std::cout << "\tnz         = "<< grid.nz << "\n";
    std::cout << "\n"; 
    std::cout << "\tdx          = "<< grid.dx  << "\n";  
    std::cout << "\tdz          = "<< grid.dz  << "\n";  
    std::cout << "\n"; 
    std::cout << "\tdt          = "<< grid.dt  << "\n";  
    std::cout << "\tnt          = "<< grid.nt  << "\n";  
    std::cout << "\n"; 
    std::cout << "\tsx_int = " << acq.sx.front() << " sx_end = " << acq.sx.back()  << " sz = " << acq.sz.front()<< "\n";
    std::cout << "\tn_shots = " << acq.n_shots << "\n";
    std::cout << "\trx_init = " << acq.rx.front() << " rx_end = " << acq.rx.back() << "\n";
    std::cout << "\tn_receivers = " << acq.n_receivers << "\n";

}

void ElasticSolver2D::free_memory() {
    if (!is_initialized) return;

    // wavefields
    cudaFree(d_vx);  d_vx = nullptr;
    cudaFree(d_vz);  d_vz = nullptr;
    cudaFree(d_txx);  d_txx = nullptr;
    cudaFree(d_tzz);  d_tzz = nullptr;
    cudaFree(d_txz);  d_txz = nullptr;

    // medium properties
    cudaFree(d_b); d_b = nullptr;
    cudaFree(d_lambda); d_lambda = nullptr;
    cudaFree(d_mu); d_mu = nullptr;

    // receivers
    if (acq.n_receivers > 0) {
        cudaFree(d_rx); d_rx = nullptr;
        cudaFree(d_rz); d_rz = nullptr;

        cudaFree(d_seismogram_p); d_seismogram_p = nullptr;
        // cudaFree(d_seismogram_vx); d_seismogram_vx = nullptr;
        // cudaFree(d_seismogram_vz); d_seismogram_vz = nullptr;
    }
    
    is_initialized = false;
}

// time marching function

void ElasticSolver2D::reset_wavefields() {
    size_t field_bytes = n_elements * sizeof(float);
    CUDA_CHECK(cudaMemset(d_vx,0,field_bytes));
    CUDA_CHECK(cudaMemset(d_vz,0,field_bytes));
    CUDA_CHECK(cudaMemset(d_txx,0,field_bytes));
    CUDA_CHECK(cudaMemset(d_tzz,0,field_bytes));
    CUDA_CHECK(cudaMemset(d_txz,0,field_bytes));

    if (acq.n_receivers > 0)  {
        size_t seis_bytes = acq.n_receivers * grid.nt * sizeof(float);
        if (d_seismogram_p != nullptr)
            CUDA_CHECK(cudaMemset(d_seismogram_p,0,seis_bytes));
        // if (d_seismogram_vx != nullptr)
        //     CUDA_CHECK(cudaMemset(d_seismogram_vx,0,seis_bytes));
        // if (d_seismogram_vz != nullptr)
        //     CUDA_CHECK(cudaMemset(d_seismogram_vz,0,seis_bytes));
    }
}

void ElasticSolver2D::inject_source(int ishot, float value) {
    if (value == 0.0f) return; // skip when wavelet is zero

    int idx = acq.sx[ishot] + acq.sz[ishot] * grid.nx;
    add_source_pressure_kernel<<<1, 1>>>(d_txx,d_tzz,idx,value);

}

void ElasticSolver2D::time_step() {
    
    // update_velocity_kernel<<<grid_dim,block_dim>>>(
    //     d_vx, d_vz, d_txx, d_tzz, d_txz,
    //     grid.nx, grid.nz, grid.dx, grid.dz, grid.dt
    // )

    // update stress wavefields
}

void ElasticSolver2D::run_modeling() {
    // checking
    if (!is_initialized) {
        fprintf(stderr, "Error: Solver not initialized. Call initialize() first.\n");
        exit(EXIT_FAILURE);
    }

    if (acq.n_shots <= 0 || acq.sx.size() < static_cast<size_t>(acq.n_shots) ||
        acq.sz.size() < static_cast<size_t>(acq.n_shots)) {
        fprintf(stderr, "Error: Invalid shot geometry.\n");
        exit(EXIT_FAILURE);
    }

    if (wavelet.data == nullptr) {
        fprintf(stderr, "Error: Wavelet data is nullptr. Generate wavelet before run_modeling().\n");
        exit(EXIT_FAILURE);
    }

    char filename[256];

    // start shot loop
    for (int ishot = 0; ishot <acq.n_shots; ++ishot ) { 
        std::cout << "\nRunning shot " << (ishot + 1) << " of " << acq.n_shots 
                  << " at (sx=" << acq.sx[ishot] << ", sz=" << acq.sz[ishot] << ")\n";
        
        reset_wavefields();
        
        // time-marching loop
        for (int it = 0; it < grid.nt; ++it) {
            inject_source(it,wavelet.data[it]);
            time_step();

        }


    }
}