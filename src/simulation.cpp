#include "simulation.hpp"

// Global constant definitions from paper
double ENERGY_SCALE = 0.8368;    // kJ/mol
double CUTOFF_DISTANCE = 2.0;    // for Ashbaugh-Hatch
double YUKAWA_CUTOFF = 4.0;      // for Debye-Hückel

double calculate_total_energy(SimulationBox box, std::vector<Eigen::Vector3d> positions, Eigen::MatrixXd sigmas, Eigen::MatrixXd lambdas, double rc) {
    
    double total_energy = 0.0;
    int n = positions.size();
    
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            double energy = calculate_pair_energy(
                box, positions[i], positions[j],
                sigmas(i, j), lambdas(i, j), rc
            );
            total_energy += energy;
        }
    }
    
    return total_energy; // kJ/mol
}
