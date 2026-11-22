#ifndef SIMULATIONS_HPP
#define SIMULATIONS_HPP

#include <Eigen/Dense>
#include <cmath>
#include <algorithm>
#include <array>

/**
 * Implementations of three equations mentioned in the CALVADOS paper so far for proteins:
 * 1. Ashbaugh-Hatch potential for hydrophobic interactions
 * 2. Periodic boundary conditions function (paper uses OpenMM, but we manually implement here)
 * 3. Minimum image convention for distance calculations
 */

// constants from paper: 
double ENERGY_SCALE = 0.8368;  // kJ/mol
double CUTOFF_DISTANCE = 2.0;  // for Ashbaugh-Hatch
double YUKAWA_CUTOFF = 4.0;    // for Debye-Hückel

// Represents a periodic simulation box
class SimulationBox {
public:
    std::array<double, 3> box_lengths;  // [L_x, L_y, L_z] in nm
    
    SimulationBox(double Lx = 10.0, double Ly = 10.0, double Lz = 10.0) {
        box_lengths[0] = Lx;
        box_lengths[1] = Ly;
        box_lengths[2] = Lz;
    }
};

/* Ashbaugh-Hatch Potential
    Modified Lennard-Jones potential for hydrophobic interactions between protein beads.
    This potential models both attractive and repulsive interactions based on the stickiness parameter lambda.
     
    Parameters: 
    r = Distance between beads
    sigma = Combined bead diameter (sigma_ij)
    lambda = Stickiness parameter (0 = repulsive, 1 = attractive)
    rc = Cutoff distance
*/
double ashbaugh_hatch_potential(double r, double sigma, double lambda, double rc = CUTOFF_DISTANCE) {

    // Avoid division by zero
    if (r < 1e-10) return 1e10;
    
    double sigma_r = sigma / r;
    double sig_r6 = sigma_r * sigma_r * sigma_r * sigma_r * sigma_r * sigma_r;
    double sig_r12 = sig_r6 * sig_r6;
    
    // LJ potential function: 4*epsilon*((sigma/r)^12 - (sigma/r)^6)
    auto lj = [&](double r_eval) -> double {
        double sr = sigma / r_eval;
        double sr6 = sr * sr * sr * sr * sr * sr;
        double sr12 = sr6 * sr6;
        return 4.0 * ENERGY_SCALE * (sr12 - sr6);
    };
    
    // Transition distance for LJ minimum: r* = 2^(1/6)*sigma ≈ 1.122*sigma
    double r_min = std::pow(2.0, 1.0/6.0) * sigma;
    
    if (r < r_min) {
        // Attractive region: r < 2^(1/6)*sigma
        double lj_r = 4.0 * ENERGY_SCALE * (sig_r12 - sig_r6);
        double lj_rc = lj(rc);
        return lj_r - lambda * lj_rc + ENERGY_SCALE * (1.0 - lambda);
    } 
    else if (r <= rc) {
        // Linear continuation region: 2^(1/6)*sigma <= r <= r_c
        double lj_r = 4.0 * ENERGY_SCALE * (sig_r12 - sig_r6);
        double lj_rc = lj(rc);
        return lambda * (lj_r - lj_rc); // Energy in kJ/mol
    } 
    else {
        // Beyond cutoff: zero energy
        return 0.0; // Energy in kJ/mol
    }
}


/* Calculate force from Ashbaugh-Hatch potential
    Computes the negative derivative of the potential with respect to distance.
    This is used for force calculations in molecular dynamics.

    Parameters:
    r = Distance between beads in nm
    sigma = Combined bead diameter in nm
    lambda = Stickiness parameter
    rc = Cutoff distance in nm
 */ 
double ashbaugh_hatch_force (double r, double sigma, double lambda,  double rc = CUTOFF_DISTANCE) {
    
    if (r < 1e-10 || r > rc) return 0.0;
    
    double sigma_r = sigma / r;
    double sig_r6 = sigma_r * sigma_r * sigma_r * sigma_r * sigma_r * sigma_r;
    double sig_r12 = sig_r6 * sig_r6;
    
    double r_min = std::pow(2.0, 1.0/6.0) * sigma;
    
    // dU/dr = -24*epsilon * (2*(sigma/r)^12 - (sigma/r)^6) / r
    double lj_derivative = 24.0 * ENERGY_SCALE * (2.0 * sig_r12 - sig_r6) / r;
    
    if (r < r_min) {
        return lj_derivative;
    } else if (r <= rc) {
        return lambda * lj_derivative;
    } else {
        return 0.0;
    }
}

/* Periodic Boundary Conditions Function
    Applies periodic boundary conditions to a separation vector, mapping it back to the primary simulation cell. This ensures interactions use the nearest periodic image of particles.
    Periodic separation: r_ij_pbc = r_j - r_i - L * nint((r_j - r_i) / L) where nint is the nearest integer function.

    Parameters:
    box The simulation box dimensions
    pos1 Position of particle 1
    pos2 Position of particle 2
*/
Eigen::Vector3d apply_periodic_boundary_conditions(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d pos2) {
    
    Eigen::Vector3d sep = pos2 - pos1;
    
    for (int i = 0; i < 3; ++i) {
        // Apply PBC: wrap back to primary cell [-L/2, L/2]
        double n_images = std::round(sep[i] / box.box_lengths[i]);
        sep[i] -= n_images * box.box_lengths[i];
    }
    
    return sep; // Separation vector with PBC applied
}

/* Minimum Image Function
    Calculates the shortest distance between two particles considering periodic boundary conditions. Uses the minimum image convention where only the distance to the nearest periodic image is considered.
    
    This distance is used for all distance-dependent potential calculations in CALVADOS.
    
    Parameters:
    box The simulation box
    pos1 Position of particle 1
    pos2 Position of particle 2
 */
double minimum_image_distance(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d pos2
) {
    Eigen::Vector3d sep = apply_periodic_boundary_conditions(box, pos1, pos2);
    return sep.norm();
}

/* Vector form of minimum image function
    Calculates the separation vector between two particles considering periodic boundary conditions.
    Uses the minimum image convention where only the nearest periodic image is considered.

    Parameters:
    box The simulation box
    pos1 Position of particle 1
    pos2 Position of particle 2
*/
Eigen::Vector3d minimum_image_vector(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d pos2) {
    return apply_periodic_boundary_conditions(box, pos1, pos2); // Separation vector with minimum image convention applied
}


/* Pair interaction energy with periodic boundaries
    Complete calculation of Ashbaugh-Hatch energy between two beads, including periodic boundary condition handling.
    
    Parameters:
        box Simulation box
        pos1 Position of bead 1
        pos2 Position of bead 2
        sigma_ij Combined diameter parameter
        lambda_ij Combined stickiness parameter
        rc Cutoff distance
*/
double calculate_pair_energy(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d& pos2, double sigma_ij, double lambda_ij, double rc = CUTOFF_DISTANCE) {
    
    double r = minimum_image_distance(box, pos1, pos2);
    
    return ashbaugh_hatch_potential(r, sigma_ij, lambda_ij, rc); // energy in kJ/mol
}


/* Calculation of force between two beads using Ashbaugh-Hatch potential and minimum image convention.
 
    Parameters:
    box Simulation box
    pos1 Position of bead 1
    pos2 Position of bead 2
    sigma_ij Combined diameter parameter
    lambda_ij Combined stickiness parameter
    rc Cutoff distance
*/
Eigen::Vector3d calculate_pair_force(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d& pos2, double sigma_ij, double lambda_ij, double rc = CUTOFF_DISTANCE) {
    
    Eigen::Vector3d r_vec = minimum_image_vector(box, pos1, pos2);
    double r = r_vec.norm();
    
    if (r < 1e-10 || r > rc) 
    {
        return Eigen::Vector3d::Zero();
    }
    
    double f_mag = ashbaugh_hatch_force(r, sigma_ij, lambda_ij, rc);

    return -f_mag * (r_vec / r);  // Negative gradient
}


/* Total energy for a system of beads.
   Computes the total Ashbaugh-Hatch energy for all pairwise interactions with handling of periodic boundary conditions.
 
    Parameters:
        box Simulation box
        positions Array of bead positions (N x 3)
        sigmas Array of diameter parameters (N x N)
        lambdas Array of stickiness parameters (N x N)
        rc Cutoff distance
*/
double calculate_total_energy(SimulationBox box, std::vector<Eigen::Vector3d> positions,  Eigen::MatrixXd sigmas, Eigen::MatrixXd lambdas, double rc = CUTOFF_DISTANCE) {
    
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

#endif  // SIMULATIONS_HPP
