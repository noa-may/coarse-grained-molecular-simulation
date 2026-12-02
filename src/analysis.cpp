#include "analysis.hpp"

#include <cmath>
#include <Eigen/Dense>

//center of mass of one protein
Eigen::Vector3d calculate_center_of_mass(Protein& protein)
{
    Eigen::Vector3d CoM = Eigen::Vector3d::Zero(); //init
    double total_mass = 0.0;

    for (const auto& residue : protein.get_residues()) {

        Eigen::Vector3d position(
            residue.position[0],
            residue.position[1],
            residue.position[2]
        );

        CoM += residue.mass * position; //mass * position of individ residues creates a 3d vector
        total_mass += residue.mass; //running total mass of entire protein
    }

    return CoM / total_mass; //vector not scalar
}

//distnce between two center of masses
double calculate_com_distance(
    Protein& protein_A,
    Protein& protein_B,
    const SimulationBox& box
)
{
    //individ centers of mass
    Eigen::Vector3d CoM_A = calculate_center_of_mass(protein_A);
    Eigen::Vector3d CoM_B = calculate_center_of_mass(protein_B);

    //separation vector
    Eigen::Vector3d separation = CoM_B - CoM_A; //dist between CoMs 3d vec xyz

    //apply minimum image convention
    separation[0] -= box.Lx * std::round(separation[0] / box.Lx);
    separation[1] -= box.Ly * std::round(separation[1] / box.Ly);
    separation[2] -= box.Lz * std::round(separation[2] / box.Lz);

    //return the distance as a norm of the 3 directions, distance formula
    //which is a scalar
    return separation.norm();
}
