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

    double stretched_force = harmonic_bond_force(0.40, 0.38);
    std::cout << "bond force at 0.40 nm: " << stretched_force << " kJ/mol/nm" << std::endl;
    assert(std::abs(stretched_force - (-160.66)) < 1e-6);

    double squeezed_force = harmonic_bond_force(0.36, 0.38);
    std::cout << "bond force at 0.36 nm: " << squeezed_force << " kJ/mol/nm" << std::endl;
    
    assert(std::abs(squeezed_force - 160.66) < 1e-6);
    std::cout << "All harmonic bond tests passed!" << std::endl;
    return 0;
}