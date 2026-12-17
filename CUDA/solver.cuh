#pragma once
#include "grid.hpp"
#include "wavelets.hpp"

class ElasticSolver2D {
public:
    GridParams grid;
    AcquisitionParams acq;
    ModelParams model;
    WaveletParams wavelet;
    
    ElasticSolver2D() = default;
    ~ElasticSolver2D();

    void initialize();
    void run_modeling();

    void free_memory();

private:
    size_t n_elements   = 0;
    bool is_initialized = false;

    void show_parameters();
    void allocate_memory();
    void reset_wavefields();
    void calculate_properties();
    void initialize_receivers();    
    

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


    
};