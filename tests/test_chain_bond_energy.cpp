#include "forces.hpp"
#include "protein.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

int main() {
    Residue::load_parameters("data/residues.csv");
    Protein three_alanines("AAA");
    std::vector<Residue> chain = three_alanines.get_residues();
    SimulationBox box(20.0, 20.0, 20.0);

    chain[0].position = {0.00, 0.0, 0.0};
    chain[1].position = {0.38, 0.0, 0.0};
    chain[2].position = {0.76, 0.0, 0.0};
    double relaxed_energy = chain_harmonic_bond_energy(chain, box);
    std::cout << "chain at rest: " << relaxed_energy << " kJ/mol" << std::endl;
    assert(std::abs(relaxed_energy) < 1e-12);

    chain[1].position = {0.40, 0.0, 0.0};
    double moved_energy = chain_harmonic_bond_energy(chain, box);
    std::cout << "middle bead moved 0.02 nm: " << moved_energy << " kJ/mol" << std::endl;
    assert(std::abs(moved_energy - 3.2132) < 1e-4);

    chain[2].position = {20.76, 0.0, 0.0};
    double wrapped_energy = chain_harmonic_bond_energy(chain, box);
    std::cout << "last bead one box length away: " << wrapped_energy << " kJ/mol" << std::endl;
    assert(std::abs(wrapped_energy - moved_energy) < 1e-9);

    std::cout << "All chain bond energy tests passed!" << std::endl;
    return 0;
}