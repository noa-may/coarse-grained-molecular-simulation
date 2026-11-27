#include "forces.hpp"

#include <stdexcept>
#include <random>
#include <array>

//resets the forces of a residue chain / sequence to 0
void reset_forces(std::vector<Residue>& chain) {
    for (Residue& bead : chain) {
        for (int axis = 0; axis < 3; ++axis) {
            bead.force[axis] = 0.0;
        }
    }
}

double ashbaugh_hatch_potential(double r, double sigma, double lambda, double rc) {

    // Avoid division by zero
    if (r < 1e-10) return 1e10;
    
    double sigma_r = sigma / r;
    double sig_r6 = sigma_r * sigma_r * sigma_r * sigma_r * sigma_r * sigma_r;
    double sig_r12 = sig_r6 * sig_r6;
    
    // LJ potential function: 4*epsilon*((sigma/r)^12 - (sigma/r)^6)
    // Using ENERGY_SCALE constant from simulation module
    const double ENERGY_SCALE = 0.8368;  // kJ/mol
    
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

double ashbaugh_hatch_force(double r, double sigma, double lambda, double rc) {
    
    if (r < 1e-10 || r > rc) return 0.0;
    
    const double ENERGY_SCALE = 0.8368;  // kJ/mol
    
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

double calculate_pair_energy(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d& pos2, double sigma_ij, double lambda_ij, double rc) {
    
    double r = minimum_image_distance(box, pos1, pos2);
    
    return ashbaugh_hatch_potential(r, sigma_ij, lambda_ij, rc); // energy in kJ/mol
}

Eigen::Vector3d calculate_pair_force(SimulationBox box, Eigen::Vector3d pos1, Eigen::Vector3d& pos2, double sigma_ij, double lambda_ij, double rc) {
    
    Eigen::Vector3d r_vec = minimum_image_vector(box, pos1, pos2);
    double r = r_vec.norm();
    
    if (r < 1e-10 || r > rc) 
    {
        return Eigen::Vector3d::Zero();
    }
    
    double f_mag = ashbaugh_hatch_force(r, sigma_ij, lambda_ij, rc);

    return -f_mag * (r_vec / r);  // Negative gradient
}

double harmonic_bond_potential(double distance, double bond_length) {
    double stretch = distance - bond_length;
    return 0.5 * harmonic_bond_spring_constant * stretch * stretch;
}

double harmonic_bond_force(double distance, double bond_length) {
    double stretch = distance - bond_length;
    return -harmonic_bond_spring_constant * stretch;
}

double chain_harmonic_bond_energy(const std::vector<Residue>& chain, SimulationBox box) {
    double total_energy = 0.0;
    for (size_t bead = 0; bead + 1 < chain.size(); ++bead) {
        const Residue& first = chain[bead];
        const Residue& second = chain[bead + 1];

        Eigen::Vector3d first_position(first.position[0], first.position[1], first.position[2]);
        Eigen::Vector3d second_position(second.position[0], second.position[1], second.position[2]);
        double distance = minimum_image_distance(box, first_position, second_position);

        double bond_length = 0.5 * (first.bond_len + second.bond_len);
        total_energy += harmonic_bond_potential(distance, bond_length);
    }
    return total_energy;
}

void add_chain_harmonic_bond_forces(std::vector<Residue>& chain, SimulationBox box) {
    for (size_t bead = 0; bead + 1 < chain.size(); ++bead) {
        Residue& first = chain[bead];
        Residue& second = chain[bead + 1];

        Eigen::Vector3d first_position(first.position[0], first.position[1], first.position[2]);
        Eigen::Vector3d second_position(second.position[0], second.position[1], second.position[2]);
        Eigen::Vector3d first_to_second = minimum_image_vector(box, first_position, second_position);
        double distance = first_to_second.norm();

        double bond_length = 0.5 * (first.bond_len + second.bond_len);
        Eigen::Vector3d force_on_second = harmonic_bond_force(distance, bond_length) * first_to_second / distance;

        for (int axis = 0; axis < 3; ++axis) {
            second.force[axis] += force_on_second[axis];
            first.force[axis] -= force_on_second[axis];
        }
    }
}

double chain_ashbaugh_hatch_energy(const std::vector<Residue>& chain, SimulationBox box) {
    double total_energy = 0.0;
    for (size_t first_bead = 0; first_bead < chain.size(); ++first_bead) {
        for (size_t second_bead = first_bead + 2; second_bead < chain.size(); ++second_bead) {
            const Residue& first = chain[first_bead];
            const Residue& second = chain[second_bead];

            Eigen::Vector3d first_position(first.position[0], first.position[1], first.position[2]);
            Eigen::Vector3d second_position(second.position[0], second.position[1], second.position[2]);

            double pair_sigma = 0.5 * (first.sigma + second.sigma);
            double pair_lambda = 0.5 * (first.lambda + second.lambda);
            total_energy += calculate_pair_energy(box, first_position, second_position, pair_sigma, pair_lambda);
        }
    }
    return total_energy;
}

double between_chains_ashbaugh_hatch_energy(const std::vector<Residue>& first_chain, const std::vector<Residue>& second_chain, SimulationBox box) {
    double total_energy = 0.0;
    for (const Residue& first : first_chain) {
        for (const Residue& second : second_chain) {
            Eigen::Vector3d first_position(first.position[0], first.position[1], first.position[2]);
            Eigen::Vector3d second_position(second.position[0], second.position[1], second.position[2]);

            double pair_sigma = 0.5 * (first.sigma + second.sigma);
            double pair_lambda = 0.5 * (first.lambda + second.lambda);
            total_energy += calculate_pair_energy(box, first_position, second_position, pair_sigma, pair_lambda);
        }
    }
    return total_energy;
}

void add_pair_ashbaugh_hatch_force(Residue& first, Residue& second, SimulationBox box) {
    // copy the positions into Eigen vectors, the type Joyce's pair force takes
    Eigen::Vector3d first_position(first.position[0], first.position[1], first.position[2]);
    Eigen::Vector3d second_position(second.position[0], second.position[1], second.position[2]);

    // CALVADOS rule: the pair's size and stickiness are the averages of the two beads
    double pair_sigma = 0.5 * (first.sigma + second.sigma);
    double pair_lambda = 0.5 * (first.lambda + second.lambda);

    // calculate_pair_force returns the force on the FIRST position it is given,
    // already using the minimum image and zero beyond the 2 nm cutoff
    Eigen::Vector3d force_on_first = calculate_pair_force(box, first_position, second_position, pair_sigma, pair_lambda);

    // Newton's third law: the second bead feels the same force in the opposite direction
    for (int axis = 0; axis < 3; ++axis) {
        first.force[axis] += force_on_first[axis];
        second.force[axis] -= force_on_first[axis];
    }
}

void add_chain_ashbaugh_hatch_forces(std::vector<Residue>& chain, SimulationBox box) {
    // every pair inside the chain once; starting at first_bead + 2 skips the bonded neighbour
    for (size_t first_bead = 0; first_bead < chain.size(); ++first_bead) {
        for (size_t second_bead = first_bead + 2; second_bead < chain.size(); ++second_bead) {
            add_pair_ashbaugh_hatch_force(chain[first_bead], chain[second_bead], box);
        }
    }
}

void add_between_chains_ashbaugh_hatch_forces(std::vector<Residue>& first_chain, std::vector<Residue>& second_chain, SimulationBox box) {
    // the two proteins are not bonded to each other, so every pair counts
    for (Residue& first : first_chain) {
        for (Residue& second : second_chain) {
            add_pair_ashbaugh_hatch_force(first, second, box);
        }
    }
}

// N_A e^2 / (4 pi epsilon_0), in kJ mol^-1 nm.
double coulomb_prefactor = 138.935457644;

static Eigen::Vector3d residue_position(Residue& residue) {
    return Eigen::Vector3d(residue.position[0], residue.position[1], residue.position[2]);
}

static double residue_debye_huckel_energy(Residue& first, Residue& second, SimulationBox box, double debye_length, double dielectric, double rc) {
    double distance = minimum_image_distance(box, residue_position(first), residue_position(second));
    return debye_huckel_potential(distance, first.charge, second.charge, debye_length, dielectric, rc);
}

double debye_huckel_potential(double distance, double charge1, double charge2, double debye_length, double dielectric, double rc) {

    if (charge1 == 0.0 || charge2 == 0.0 || distance > rc) return 0.0;
    return coulomb_prefactor * charge1 * charge2 / dielectric * (std::exp(-distance / debye_length) / distance - std::exp(-rc / debye_length) / rc);
}

double debye_huckel_force(double distance, double charge1, double charge2, double debye_length, double dielectric, double rc) {

    if (charge1 == 0.0 || charge2 == 0.0 || distance > rc) return 0.0;
    return coulomb_prefactor * charge1 * charge2 / dielectric *
           std::exp(-distance / debye_length) * (1.0 / (distance * distance) + 1.0 / (debye_length * distance));
}

double chain_debye_huckel_energy(std::vector<Residue>& chain, SimulationBox box, double debye_length, double dielectric, double rc) {

    double energy = 0.0;
    for (size_t i = 0; i < chain.size(); ++i) {
        for (size_t j = i + 2; j < chain.size(); ++j) {
            energy += residue_debye_huckel_energy(chain[i], chain[j], box, debye_length, dielectric, rc);
        }
    }
    return energy;
}

double between_chains_debye_huckel_energy(std::vector<Residue>& first_chain, std::vector<Residue>& second_chain, SimulationBox box, double debye_length, double dielectric, double rc) {

    double energy = 0.0;

    for (size_t i = 0; i < first_chain.size(); ++i) {
        for (size_t j = 0; j < second_chain.size(); ++j) {
            energy += residue_debye_huckel_energy(first_chain[i], second_chain[j], box, debye_length, dielectric, rc);
        }
    }
    return energy;
}

void add_pair_debye_huckel_force(Residue& first, Residue& second, SimulationBox box, double debye_length, double dielectric, double rc) {
                                    
    Eigen::Vector3d separation = minimum_image_vector(box, residue_position(first), residue_position(second));
    double distance = separation.norm();
    double magnitude = debye_huckel_force(distance, first.charge, second.charge, debye_length, dielectric, rc);

    if (magnitude == 0.0) return;

    Eigen::Vector3d force_on_second = magnitude * separation / distance;

    for (int axis = 0; axis < 3; ++axis) {
        first.force[axis] -= force_on_second[axis];
        second.force[axis] += force_on_second[axis];
    }
}

void add_chain_debye_huckel_forces(std::vector<Residue>& chain, SimulationBox box, double debye_length, double dielectric, double rc) {

    for (size_t i = 0; i < chain.size(); ++i) {
        for (size_t j = i + 2; j < chain.size(); ++j) {
            add_pair_debye_huckel_force(chain[i], chain[j], box, debye_length, dielectric, rc);
        }
    }
}

void add_between_chains_debye_huckel_forces(std::vector<Residue>& first_chain, std::vector<Residue>& second_chain, SimulationBox box, double debye_length, double dielectric, double rc) {
                                                
    for (size_t i = 0; i < first_chain.size(); ++i) {
        for (size_t j = 0; j < second_chain.size(); ++j) {
            add_pair_debye_huckel_force(first_chain[i], second_chain[j], box, debye_length, dielectric, rc);
        }
    }
}

//summing all the forces together, all equations, on residue - residue forces within a protein, and between two proteins as well
void calculate_forces(
    Protein& protein_A,
    Protein& protein_B,
    const SimulationBox& box,
    double debye_length,
    double dielectric,
    double rc
) {
    // Reference the original residue vectors
    std::vector<Residue>& chain_A = protein_A.get_residues();
    std::vector<Residue>& chain_B = protein_B.get_residues();

    // Reset forces so theres no lingering values from a previous calculation
    reset_forces(chain_A);
    reset_forces(chain_B);

    // Harmonic bond forces
    add_chain_harmonic_bond_forces(chain_A, box);
    add_chain_harmonic_bond_forces(chain_B, box);

    // Intrachain Ashbaugh-Hatch forces
    add_chain_ashbaugh_hatch_forces(chain_A, box);
    add_chain_ashbaugh_hatch_forces(chain_B, box);

    // Interchain Ashbaugh-Hatch forces
    add_between_chains_ashbaugh_hatch_forces(
        chain_A, chain_B, box
    );

    // Intrachain Debye-Huckel forces
    add_chain_debye_huckel_forces(
        chain_A, box, debye_length, dielectric, rc
    );

    add_chain_debye_huckel_forces(
        chain_B, box, debye_length, dielectric, rc
    );

    // Interchain Debye-Huckel forces
    add_between_chains_debye_huckel_forces(
        chain_A, chain_B, box,
        debye_length, dielectric, rc
    );
}

//langevin integrator helper functions
//friction force acting opposite to the velocity.
std::array<double, 3> calc_friction_force(
    const Residue& bead,
    double friction
){
    std::array<double, 3> friction_force;

    for (int i = 0; i < 3; i++){
        friction_force[i] = bead.mass * bead.velocity[i] * (-friction);
    }

    return friction_force;
    
}

//stochastic thermal force.
std::array<double, 3> calc_random_force(
    const Residue& bead,
    double temperature,
    double friction,
    double dt,
    std::mt19937& rng,
    std::normal_distribution<double>& normal
){

    std::array<double, 3> random_force;

    //constant kJ / mol*K
    double kB = 0.008314462618;

    double term_1 = std::sqrt((2.0 * friction * bead.mass * kB * temperature) / dt);

    for (int i = 0; i < 3 ; i++){
        random_force[i] = term_1 * normal(rng); //inputting the random number into the normal dist
    }
    return random_force;
}

