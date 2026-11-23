#include "forces.hpp"
#include "protein.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

int main() {
    Residue::load_parameters("data/residues.csv");
    Protein tyrosine_alanine_phenylalanine("YAF");
    std::vector<Residue> chain = tyrosine_alanine_phenylalanine.get_residues();
    SimulationBox box(20.0, 20.0, 20.0);

    chain[0].position = {0.00, 0.0, 0.0};
    chain[1].position = {0.38, 0.0, 0.0};
    chain[2].position = {0.72, 0.0, 0.0};
    double sticky_pair_energy = chain_ashbaugh_hatch_energy(chain, box);
    std::cout << "Y and F at 0.72 nm: " << sticky_pair_energy << " kJ/mol" << std::endl;
    assert(std::abs(sticky_pair_energy - (-0.768465)) < 1e-5);

    chain[1].position = {0.05, 0.0, 0.0};
    double neighbour_moved_energy = chain_ashbaugh_hatch_energy(chain, box);
    std::cout << "A pushed onto Y (bonded, so skipped): " << neighbour_moved_energy << " kJ/mol" << std::endl;
    assert(std::abs(neighbour_moved_energy - sticky_pair_energy) < 1e-12);

    chain[2].position = {20.72, 0.0, 0.0};
    double wrapped_energy = chain_ashbaugh_hatch_energy(chain, box);
    std::cout << "F one box length away: " << wrapped_energy << " kJ/mol" << std::endl;
    assert(std::abs(wrapped_energy - sticky_pair_energy) < 1e-9);

    chain[2].position = {2.50, 0.0, 0.0};
    double beyond_cutoff_energy = chain_ashbaugh_hatch_energy(chain, box);
    std::cout << "F at 2.5 nm, beyond the 2 nm cutoff: " << beyond_cutoff_energy << " kJ/mol" << std::endl;
    assert(std::abs(beyond_cutoff_energy) < 1e-12);

    std::cout << "All chain Ashbaugh-Hatch energy tests passed!" << std::endl;
    return 0;
}