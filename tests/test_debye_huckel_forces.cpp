#include "forces.hpp"
#include "protein.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

int main() {
    Residue::load_parameters("data/residues.csv");
    SimulationBox box(20.0, 20.0, 20.0);
    double debye_length = 0.794;
    double dielectric = 80.0;
    double step = 1e-6;

    // inside one chain: K-A-D, A has no charge, so only K and D feel each other
    Protein lysine_alanine_aspartate("KAD");
    std::vector<Residue> chain = lysine_alanine_aspartate.get_residues();
    chain[0].position = {0.00, 0.0, 0.0};
    chain[1].position = {0.38, 0.0, 0.0};
    chain[2].position = {0.72, 0.0, 0.0};
    add_chain_debye_huckel_forces(chain, box, debye_length, dielectric);
    std::cout << "chain x forces: " << chain[0].force[0] << ", " << chain[1].force[0] << ", " << chain[2].force[0] << " kJ/mol/nm" << std::endl;
    assert(chain[0].force[0] > 0.0);
    assert(std::abs(chain[1].force[0]) < 1e-12);
    assert(std::abs(chain[0].force[0] + chain[2].force[0]) < 1e-12);

    // the energy only depends on the K-D distance, so move D and take the slope of the pair energy
    double energy_after = debye_huckel_potential(0.72 + step, chain[0].charge, chain[2].charge, debye_length, dielectric);
    double energy_before = debye_huckel_potential(0.72 - step, chain[0].charge, chain[2].charge, debye_length, dielectric);
    double chain_slope_force = -(energy_after - energy_before) / (2.0 * step);
    std::cout << "D force from the energy slope: " << chain_slope_force << " kJ/mol/nm" << std::endl;
    assert(std::abs(chain_slope_force - chain[2].force[0]) < 1e-6);

    // between two chains: K-A and D-A, the two A beads far away
    Protein lysine_alanine("KA");
    Protein aspartate_alanine("DA");
    std::vector<Residue> first_chain = lysine_alanine.get_residues();
    std::vector<Residue> second_chain = aspartate_alanine.get_residues();
    first_chain[0].position = {0.00, 0.0, 0.0};
    first_chain[1].position = {0.00, 5.0, 0.0};
    second_chain[0].position = {0.72, 0.0, 0.0};
    second_chain[1].position = {0.72, 10.0, 0.0};
    add_between_chains_debye_huckel_forces(first_chain, second_chain, box, debye_length, dielectric);
    std::cout << "between chains x forces on K and D: " << first_chain[0].force[0] << ", " << second_chain[0].force[0] << " kJ/mol/nm" << std::endl;
    assert(std::abs(first_chain[0].force[0] + second_chain[0].force[0]) < 1e-12);

    double between_energy_after = debye_huckel_potential(0.72 + step, first_chain[0].charge, second_chain[0].charge, debye_length, dielectric);
    double between_energy_before = debye_huckel_potential(0.72 - step, first_chain[0].charge, second_chain[0].charge, debye_length, dielectric);
    double between_slope_force = -(between_energy_after - between_energy_before) / (2.0 * step);
    std::cout << "D force from the energy slope: " << between_slope_force << " kJ/mol/nm" << std::endl;
    assert(std::abs(between_slope_force - second_chain[0].force[0]) < 1e-6);


    std::cout << "All Debye-Huckel force tests passed!" << std::endl;
    return 0;
}