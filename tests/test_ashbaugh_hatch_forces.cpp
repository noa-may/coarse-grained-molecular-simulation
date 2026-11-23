#include "forces.hpp"
#include "protein.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

int main() {
    Residue::load_parameters("data/residues.csv");
    SimulationBox box(20.0, 20.0, 20.0);
    double step = 1e-6;

    // inside one chain: Y-A-F, only Y and F interact
    Protein tyrosine_alanine_phenylalanine("YAF");
    std::vector<Residue> chain = tyrosine_alanine_phenylalanine.get_residues();
    chain[0].position = {0.00, 0.0, 0.0};
    chain[1].position = {0.38, 0.0, 0.0};
    chain[2].position = {0.72, 0.0, 0.0};
    add_chain_ashbaugh_hatch_forces(chain, box);
    std::cout << "chain x forces: " << chain[0].force[0] << ", " << chain[1].force[0] << ", " << chain[2].force[0] << " kJ/mol/nm" << std::endl;
    assert(chain[0].force[0] > 0.0);
    assert(std::abs(chain[1].force[0]) < 1e-12);
    assert(std::abs(chain[0].force[0] + chain[2].force[0]) < 1e-12);

    chain[2].position[0] = 0.72 + step;
    double energy_after = chain_ashbaugh_hatch_energy(chain, box);
    chain[2].position[0] = 0.72 - step;
    double energy_before = chain_ashbaugh_hatch_energy(chain, box);
    double chain_slope_force = -(energy_after - energy_before) / (2.0 * step);
    std::cout << "F force from the energy slope: " << chain_slope_force << " kJ/mol/nm" << std::endl;
    assert(std::abs(chain_slope_force - chain[2].force[0]) < 1e-6);

    // between two chains: Y-A and F-A, the two A beads far away
    Protein tyrosine_alanine("YA");
    Protein phenylalanine_alanine("FA");
    std::vector<Residue> first_chain = tyrosine_alanine.get_residues();
    std::vector<Residue> second_chain = phenylalanine_alanine.get_residues();
    first_chain[0].position = {0.00, 0.0, 0.0};
    first_chain[1].position = {0.00, 5.0, 0.0};
    second_chain[0].position = {0.72, 0.0, 0.0};
    second_chain[1].position = {0.72, 10.0, 0.0};
    add_between_chains_ashbaugh_hatch_forces(first_chain, second_chain, box);
    std::cout << "between chains x forces on Y and F: " << first_chain[0].force[0] << ", " << second_chain[0].force[0] << " kJ/mol/nm" << std::endl;
    assert(std::abs(first_chain[0].force[0] - chain[0].force[0]) < 1e-12);
    assert(std::abs(first_chain[0].force[0] + second_chain[0].force[0]) < 1e-12);

    second_chain[0].position[0] = 0.72 + step;
    double between_energy_after = between_chains_ashbaugh_hatch_energy(first_chain, second_chain, box);
    second_chain[0].position[0] = 0.72 - step;
    double between_energy_before = between_chains_ashbaugh_hatch_energy(first_chain, second_chain, box);
    double between_slope_force = -(between_energy_after - between_energy_before) / (2.0 * step);
    std::cout << "F force from the energy slope: " << between_slope_force << " kJ/mol/nm" << std::endl;
    assert(std::abs(between_slope_force - second_chain[0].force[0]) < 1e-6);

    std::cout << "All Ashbaugh-Hatch force tests passed!" << std::endl;
    return 0;
}