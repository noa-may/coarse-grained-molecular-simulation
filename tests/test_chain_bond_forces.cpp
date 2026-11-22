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
    chain[1].position = {0.40, 0.0, 0.0};
    chain[2].position = {0.76, 0.0, 0.0};
    add_chain_harmonic_bond_forces(chain, box);
    std::cout << "x forces: " << chain[0].force[0] << ", " << chain[1].force[0] << ", " << chain[2].force[0] << " kJ/mol/nm" << std::endl;
    assert(std::abs(chain[0].force[0] - 160.66) < 1e-6);
    assert(std::abs(chain[1].force[0] - (-321.32)) < 1e-6);
    assert(std::abs(chain[2].force[0] - 160.66) < 1e-6);

    double total_force = chain[0].force[0] + chain[1].force[0] + chain[2].force[0];
    std::cout << "sum of forces: " << total_force << std::endl;
    assert(std::abs(total_force) < 1e-9);

    double step = 1e-6;
    chain[1].position[0] = 0.40 + step;
    double energy_after = chain_harmonic_bond_energy(chain, box);
    chain[1].position[0] = 0.40 - step;
    double energy_before = chain_harmonic_bond_energy(chain, box);
    double slope_force = -(energy_after - energy_before) / (2.0 * step);
    std::cout << "middle bead force from the energy slope: " << slope_force << " kJ/mol/nm" << std::endl;
    assert(std::abs(slope_force - chain[1].force[0]) < 1e-3);

    std::cout << "All chain bond force tests passed!" << std::endl;
    return 0;
}