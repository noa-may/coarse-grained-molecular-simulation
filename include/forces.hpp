#include <Eigen/Dense>
#include <cmath>
#include <vector>
#include <random>


#include "boundary.hpp"
#include "utils.hpp"
#include "protein.hpp"

#pragma once

/*
 Force field calculations for CALVADOS simulations.
 Implements the Ashbaugh-Hatch potential for hydrophobic interactions
 and pair force/energy calculations with periodic boundary conditions.
 */

/* Ashbaugh-Hatch Potential
    Modified Lennard-Jones potential for hydrophobic interactions between protein beads.
    This potential models both attractive and repulsive interactions based on the stickiness parameter lambda.
     
    Parameters: 
    r = Distance between beads
    sigma = Combined bead diameter (sigma_ij)
    lambda = Stickiness parameter (0 = repulsive, 1 = attractive)
    rc = Cutoff distance
*/
double ashbaugh_hatch_potential(double r, double sigma, double lambda, double rc = 2.0);

/* Calculate force from Ashbaugh-Hatch potential
    Computes the negative derivative of the potential with respect to distance.
    This is used for force calculations in molecular dynamics.

    Parameters:
    r = Distance between beads in nm
    sigma = Combined bead diameter in nm
    lambda = Stickiness parameter
    rc = Cutoff distance in nm
 */ 
double ashbaugh_hatch_force(double r, double sigma, double lambda, double rc = 2.0);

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
double calculate_pair_energy(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d& pos2, double sigma_ij, double lambda_ij, double rc = 2.0);

/* Calculation of force between two beads using Ashbaugh-Hatch potential and minimum image convention.
 
    Parameters:
    box Simulation box
    pos1 Position of bead 1
    pos2 Position of bead 2
    sigma_ij Combined diameter parameter
    lambda_ij Combined stickiness parameter
    rc Cutoff distance
*/
Eigen::Vector3d calculate_pair_force(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d& pos2, double sigma_ij, double lambda_ij, double rc = 2.0);

// spring constant of the bond between neighbouring beads, in kJ/mol/nm^2
const double harmonic_bond_spring_constant = 8033.0;

// energy of one bond in kJ/mol, distances in nm
double harmonic_bond_potential(double distance, double bond_length);

// force along the bond in kJ/mol/nm: positive pushes the two beads apart, negative pulls them together
double harmonic_bond_force(double distance, double bond_length);

// total bond energy of one chain in kJ/mol: one spring between each pair of neighbouring beads
double chain_harmonic_bond_energy(const std::vector<Residue>& chain, SimulationBox box);

// adds the bond force to every bead of one chain, in kJ/mol/nm; it adds to bead.force, so set forces to zero first
void add_chain_harmonic_bond_forces(std::vector<Residue>& chain, SimulationBox box);

// Ashbaugh-Hatch energy of one chain in kJ/mol: every pair of beads except bonded neighbours, nothing beyond 2 nm
double chain_ashbaugh_hatch_energy(const std::vector<Residue>& chain, SimulationBox box);

// Ashbaugh-Hatch energy between two chains in kJ/mol: every bead of one with every bead of the other, nothing beyond 2 nm
double between_chains_ashbaugh_hatch_energy(const std::vector<Residue>& first_chain, const std::vector<Residue>& second_chain, SimulationBox box);

// adds the Ashbaugh-Hatch force between two beads to both of them, equal and opposite; adds to bead.force
void add_pair_ashbaugh_hatch_force(Residue& first, Residue& second, SimulationBox box);

// adds the Ashbaugh-Hatch force inside one chain to every bead, skipping bonded neighbours; adds to bead.force
void add_chain_ashbaugh_hatch_forces(std::vector<Residue>& chain, SimulationBox box);

// adds the Ashbaugh-Hatch force between two chains to every bead of both; adds to bead.force
void add_between_chains_ashbaugh_hatch_forces(std::vector<Residue>& first_chain, std::vector<Residue>& second_chain, SimulationBox box);

// Debye-Huckel inputs: distance and Debye length in nm, charges in elementary charge units, and a dimensionless relative dielectric constant. 
// Energies are in kJ/mol and radial forces in kJ/mol/nm; positive force is repulsive.
double debye_huckel_potential(double distance, double charge1, double charge2, double debye_length, double dielectric, double rc = 4.0);
double debye_huckel_force(double distance, double charge1, double charge2,double debye_length, double dielectric, double rc = 4.0);

// These functions use minimum-image distances and accumulate forces.
// Intrachain interactions exclude bonded neighbors; interchain inputs must be distinct.
double chain_debye_huckel_energy(const std::vector<Residue>& chain, SimulationBox box, double debye_length, double dielectric, double rc = 4.0);
double between_chains_debye_huckel_energy(const std::vector<Residue>& first_chain, const std::vector<Residue>& second_chain, SimulationBox box, double debye_length, double dielectric, double rc = 4.0);
void add_pair_debye_huckel_force(Residue& first, Residue& second, SimulationBox box, double debye_length, double dielectric, double rc = 4.0);
void add_chain_debye_huckel_forces(std::vector<Residue>& chain, SimulationBox box, double debye_length, double dielectric, double rc = 4.0);
void add_between_chains_debye_huckel_forces(std::vector<Residue>& first_chain, std::vector<Residue>& second_chain, SimulationBox box, double debye_length, double dielectric, double rc = 4.0);

//*Reset forces function to set them to 0
void reset_forces(std::vector<Residue>& chain);

/*calculate summation of forces
Parameters:
   protein_a
   protein_b
   simulation box object
   debye length param
   dielectric param
   rc param
*/
void calculate_forces(
    Protein& protein_A,
    Protein& protein_B,
    const SimulationBox& box,
    double debye_length,
    double dielectric,
    double rc
);

//langevin integrator helper functions
//friction force acting opposite to the velocity.
std::array<double, 3> calc_friction_force(
    const Residue& bead,
    double friction
);

//stochastic thermal force.
std::array<double, 3> calc_random_force(
    const Residue& bead,
    double temperature,
    double friction,
    double dt,
    std::mt19937& rng,
    std::normal_distribution<double>& normal
);
