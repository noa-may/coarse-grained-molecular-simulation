#include "forces.hpp"

#include <cassert>
#include <cmath>
#include <iostream>

int main() {
    double energy = harmonic_bond_potential(0.40, 0.38);
    std::cout << "bond energy at 0.40 nm: " << energy << " kJ/mol" << std::endl;
    assert(std::abs(energy - 1.6066) < 1e-4);

    double relaxed_energy = harmonic_bond_potential(0.38, 0.38);
    std::cout << "bond energy at 0.38 nm: " << relaxed_energy << " kJ/mol" << std::endl;
    assert(std::abs(relaxed_energy) < 1e-12);

    std::cout << "All harmonic bond tests passed!" << std::endl;
    return 0;
}