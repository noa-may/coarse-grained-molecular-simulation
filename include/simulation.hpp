#ifndef SIMULATION_HPP
#define SIMULATION_HPP

#include <Eigen/Dense>
#include <vector>

#include "boundary.hpp"
#include "utils.hpp"
#include "forces.hpp"

// Main simulation orchestrator.
// At the moment it coordinates boundary conditions, force calculations, and system-level energy computations.

// Global constants from paper
extern double ENERGY_SCALE;      // kJ/mol
extern double CUTOFF_DISTANCE;   // for Ashbaugh-Hatch
extern double YUKAWA_CUTOFF;     // for Debye-Hückel

/* Total energy for a system of beads.
   Computes the total Ashbaugh-Hatch energy for all pairwise interactions with handling of periodic boundary conditions.
 
    Parameters:
        box Simulation box
        positions Array of bead positions (N x 3)
        sigmas Array of diameter parameters (N x N)
        lambdas Array of stickiness parameters (N x N)
        rc Cutoff distance
*/
double calculate_total_energy(SimulationBox box, std::vector<Eigen::Vector3d> positions, Eigen::MatrixXd sigmas, Eigen::MatrixXd lambdas, double rc = 2.0);

#endif  // SIMULATION_HPP
