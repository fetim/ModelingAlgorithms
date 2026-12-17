#include <iostream>
#include <chrono>
#include <cstdio>
#include "grid.hpp"
#include "solver.cuh"

int main(){

    auto t_start = std::chrono::steady_clock::now();
    std::cout << "2D Velocity-Stress Wave Equation.\n";

    ElasticSolver2D wavefields;

    std::cout << "Initilize wavefields. \n";
    wavefields.initialize();

    wavefields.run_modeling();
    
    wavefields.free_memory();

    std::chrono::duration<double> elapsed_time = std::chrono::steady_clock::now() - t_start;
    std::cout << "\nElapsed time = " <<  elapsed_time.count() << " s.\n";
    
    return 0;
}