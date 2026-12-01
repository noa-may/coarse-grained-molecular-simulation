#pragma once

#include "protein.hpp"
#include "utils.hpp"
#include <Eigen/Dense>

//init center of mass distance
Eigen::Vector3d calculate_center_of_mass(Protein& protein);

//center of mass distance calc
double calculate_CoM_distance(
    Protein& protein_A,
    Protein& protein_B,
    const SimulationBox& box
);
