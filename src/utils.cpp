#include "utils.hpp"
#include "protein.hpp"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

// //sequence input and output
// def read_fasta(const std::string& filepath);

// ref write_fasta()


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
// PBC (Periodic boundary conditions)
Eigen::Vector3d apply_periodic_boundary_conditions(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d pos2) {
    
    Eigen::Vector3d sep = pos2 - pos1;
    
    for (int i = 0; i < 3; ++i) {
        // Apply PBC: wrap back to primary cell [-L/2, L/2]
        double n_images = std::round(sep[i] / box.box_lengths[i]);
        sep[i] -= n_images * box.box_lengths[i];
    }
    
    return sep; // Separation vector with PBC applied
}

// Minimum image distance
double minimum_image_distance(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d pos2) {
    Eigen::Vector3d sep = apply_periodic_boundary_conditions(box, pos1, pos2);
    return sep.norm();
}

Eigen::Vector3d minimum_image_vector(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d pos2) {
    return apply_periodic_boundary_conditions(box, pos1, pos2); // Separation vector with minimum image convention applied
}

//wrap position function for the integration loop
void wrap_position(
    std::array<double, 3>& position,
    const SimulationBox& box
) {
    position[0] -= box.Lx * std::floor(position[0] / box.Lx);
    position[1] -= box.Ly * std::floor(position[1] / box.Ly);
    position[2] -= box.Lz * std::floor(position[2] / box.Lz);
}
