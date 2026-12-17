#pragma once
#include <vector>

inline constexpr float PI = 3.14159265358979323846f;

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
    int n_shots = 0;
    std::vector<int> sx; // shot X indices
    std::vector<int> sz; // shot Z indices

    int n_receivers = 0;
    std::vector<int> rx; // receiver X indices
    std::vector<int> rz; // receiver Z indices

    // intput
    void setup_shot_line(int x_start, int x_end, int dx_shot, int z_depth) {
        sx.clear();
        sz.clear();

        for (int x = x_start; x <= x_end; x += dx_shot)
        {
            sx.push_back(x);
            sz.push_back(z_depth);
        }
        n_shots = static_cast<int>(sx.size());
    }

    // input in grid points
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