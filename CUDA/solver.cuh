#pragma once
#include "grid.hpp"
#include "wavelets.hpp"
#include <cuda_runtime.h>

class ElasticSolver2D {
public:
    // Configuraton
    GridParams grid;
    AcquisitionParams acq;
    ModelParams model;
    WaveletParams wavelet;
    
    ElasticSolver2D() = default;
    ~ElasticSolver2D();

    // high level
    void initialize();
    void run_modeling();
    void free_memory();

private:
    // Internal setup helpers
    void calculate_properties();
    void allocate_memory();
    void initialize_receivers();    
    
    void show_parameters();

    // time marching & I/O
    void reset_wavefields();
    void inject_source(int ishot, float value);
    void time_step();
    void record_receiver(int step);
    void save_snapshot(const char* filepath);
    void save_seismogram(const char* filepath);
    
    // setup    
    size_t n_elements   = 0;
    bool is_initialized = false;

    // wavefields
    float *d_vx = nullptr; float *d_vz = nullptr;
    float *d_txx = nullptr; float *d_tzz = nullptr; float *d_txz = nullptr;

    // acquisition geometry
    int *d_rx = nullptr; int *d_rz = nullptr;
    int *d_sx = nullptr; int *d_sz = nullptr;

    // seismogram 
    float *d_seismogram_p = nullptr;
    float *d_seismogram_vx = nullptr;
    float *d_seismogram_vz = nullptr;

    // medium properties
    float *d_b; float *d_lambda; float *d_mu;

    // gpu thread dim
    dim3 block_dim;
    dim3 grid_dim;

    
};