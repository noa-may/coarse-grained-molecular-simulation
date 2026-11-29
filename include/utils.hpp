//this is a utilities file, meaning it contains
//standalone functions that can be used regardless of class

//these are modelled after the calvados functions

#pragma once

#include <string>
#include <unordered_map>

#include <Eigen/Dense>
#include <cmath>
#include <algorithm>
#include <array>
#include "boundary.hpp"

// //sequence input and output
// std::string read_fasta(const std::string& filepath);

// void write_fasta();


// //sequence analysis
// get_qs()

// calc_mw()

// calc_SCD()

// calc_SHD()

// //sequence manipulation
// shuffle_str()
// split_seq()

// //this one would be our own new function to
// //allocate the charges to all one side of the molecule
// organize_charges()



//////////////////////////////////////////
/* Periodic Boundary Conditions Function
    Applies periodic boundary conditions to a separation vector, mapping it back to the primary simulation cell. This ensures interactions use the nearest periodic image of particles.
    Periodic separation: r_ij_pbc = r_j - r_i - L * nint((r_j - r_i) / L) where nint is the nearest integer function.

    Parameters:
    box The simulation box dimensions
    pos1 Position of particle 1
    pos2 Position of particle 2
*/
Eigen::Vector3d apply_periodic_boundary_conditions(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d pos2);

/* Minimum Image Function
    Calculates the shortest distance between two particles considering periodic boundary conditions. Uses the minimum image convention where only the distance to the nearest periodic image is considered.
    
    This distance is used for all distance-dependent potential calculations in CALVADOS.
    
    Parameters:
    box The simulation box
    pos1 Position of particle 1
    pos2 Position of particle 2
 */
double minimum_image_distance(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d pos2);

/* Vector form of minimum image function
    Calculates the separation vector between two particles considering periodic boundary conditions.
    Uses the minimum image convention where only the nearest periodic image is considered.

    Parameters:
    box The simulation box
    pos1 Position of particle 1
    pos2 Position of particle 2
*/
Eigen::Vector3d minimum_image_vector(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d pos2);

//wrap position function for the integration loop
void wrap_position(
    std::array<double, 3>& position,
    const SimulationBox& box
);
