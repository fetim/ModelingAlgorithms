#pragma once
#include <cmath>
#include "grid.hpp"

struct WaveletParams {
    float f0 = 15.0f; // central frequency
    float t0 = 0.08f; // Time delay
    float amp = 1.0f; // amplitude
    float* data = nullptr; // host array

    void generate_ricker_wavelet(int nt, float dt) {
        if (data != nullptr)
        {
            delete[] data;
        }
        data = new float[nt];

        for (int t = 0; t < nt; ++t) {
            float time = t * dt - t0;
            float a = PI * f0 * time;
            float a2 = a * a;
            data[t] = amp * (1.0f - 2.0f *a2) * std::exp(-a2);
        }
    }
};

inline void free_wavelet(WaveletParams& wavelet) {
    delete [] wavelet.data;
    wavelet.data = nullptr;
}
