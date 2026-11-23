#include "forces.hpp"
#include "protein.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

int main() {
    Residue::load_parameters("data/residues.csv");
    Protein tyrosine_alanine("YA");
    Protein phenylalanine_alanine("FA");
    std::vector<Residue> first_chain = tyrosine_alanine.get_residues();
    std::vector<Residue> second_chain = phenylalanine_alanine.get_residues();
    SimulationBox box(20.0, 20.0, 20.0);

    first_chain[0].position = {0.00, 0.0, 0.0};
    first_chain[1].position = {0.00, 5.0, 0.0};
    second_chain[0].position = {0.72, 0.0, 0.0};
    second_chain[1].position = {0.72, 10.0, 0.0};
    double sticky_pair_energy = between_chains_ashbaugh_hatch_energy(first_chain, second_chain, box);
    std::cout << "only Y and F close, at 0.72 nm: " << sticky_pair_energy << " kJ/mol" << std::endl;
    assert(std::abs(sticky_pair_energy - (-0.768465)) < 1e-5);

    double swapped_energy = between_chains_ashbaugh_hatch_energy(second_chain, first_chain, box);
    std::cout << "same chains in the other order: " << swapped_energy << " kJ/mol" << std::endl;
    assert(std::abs(swapped_energy - sticky_pair_energy) < 1e-12);

    second_chain[1].position = {0.72, 5.0, 0.0};
    double two_pairs_energy = between_chains_ashbaugh_hatch_energy(first_chain, second_chain, box);
    double alanine_pair_energy = ashbaugh_hatch_potential(0.72, first_chain[1].sigma, first_chain[1].lambda);
    std::cout << "Y-F and A-A both at 0.72 nm: " << two_pairs_energy << " kJ/mol, expected " << sticky_pair_energy + alanine_pair_energy << std::endl;
    assert(std::abs(two_pairs_energy - (sticky_pair_energy + alanine_pair_energy)) < 1e-12);

    second_chain[0].position = {2.50, 0.0, 0.0};
    second_chain[1].position = {2.50, 5.0, 0.0};
    double beyond_cutoff_energy = between_chains_ashbaugh_hatch_energy(first_chain, second_chain, box);
    std::cout << "chains 2.5 nm apart, beyond the 2 nm cutoff: " << beyond_cutoff_energy << " kJ/mol" << std::endl;
    assert(std::abs(beyond_cutoff_energy) < 1e-12);

    std::cout << "All between-chains Ashbaugh-Hatch energy tests passed!" << std::endl;
    return 0;
}