#pragma once
#include <vector>

struct GridParams {
    int nx = 512;           // Grid points in X
    int nz = 512;           // Grid points in Z
    float dx = 5.0f;        // Spatial step X (m)
    float dz = 5.0f;        // Spatial step Z (m)
    float dt = 0.0005f;     // Time step (s)
    int nt = 1000;          // Total time steps
    int snapshot_interval = 100;
};

struct ModelParams {
    float rho = 2000.0f;
    float vp  = 3000.0f;
    float vs  = 1800.0f;
};
struct AcquisitionParams {
    int sx = 256;
    int sy = 256;

    int n_receivers = 0;
    std::vector<int> rx; // receiver X indices
    std::vector<int> rz; // receiver Z indices

    void setup_receiver_line(int x_start, int x_end, int dx_rec, int z_depth) {
        rx.clear();
        rz.clear();

        for (int x = x_start; x <= x_end; x += dx_rec) {
            rx.push_back(x);
            rz.push_back(z_depth);
        }
        n_receivers = static_cast<int>(rx.size());
    }
};

struct WaveletParams {
    float f0 = 15.0f; // central frequency
    float t0 = 0.08f; // Time delay
    float amp = 1.0f; // amplitude
};
