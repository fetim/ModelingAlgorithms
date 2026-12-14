#include "solver.cuh"
#include <cuda_runtime.h>
#include <cmath>
#include <cstdio>
#include <vector>
#include <iostream>

#define CUDA_CHECK(call) \
    do { \
        cudaError_t err = call; \
        if (err != cudaSuccess) { \
            fprintf(stderr, "CUDA error at %s:%d: %s\n", __FILE__, __LINE__, cudaGetErrorString(err)); \
            exit(EXIT_FAILURE); \
        } \
    } while (0)

// --- Class Implementation ---
ElasticSolver2D::~ElasticSolver2D() {
    free_memory();
}

void ElasticSolver2D::initialize() {
    if (is_initialized) 
        free_memory();

    n_elements = static_cast<size_t> (grid.nx * grid.nz);
    allocate_memory();
    show_parameters();
    calculate_properties();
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

}

void ElasticSolver2D::allocate_memory() {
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

    is_initialized = true;
}

void ElasticSolver2D::calculate_properties() {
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
void ElasticSolver2D::initialize_receivers() {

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

    
    is_initialized = false;
}