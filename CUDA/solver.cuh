#pragma once
#include "grid.hpp"

class ElasticSolver2D {
public:
    GridParams grid;
    AcquisitionParams acq;
    ModelParams model;
    WaveletParams wavelet;
    
    ElasticSolver2D() = default;
    ~ElasticSolver2D();

    void initialize();

    void free_memory();

private:
    size_t n_elements   = 0;
    bool is_initialized = false;

    void show_parameters();
    void allocate_memory();
    void calculate_properties();
    void initialize_receivers();    
    void initialize_source();

    // wavefields
    float *d_vx = nullptr; float *d_vz = nullptr;
    float *d_txx = nullptr; float *d_tzz = nullptr; float *d_txz = nullptr;

    // medium properties
    float *d_b; float *d_lambda; float *d_mu;


    
};