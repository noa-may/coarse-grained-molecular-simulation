#include "forces.hpp"

#include <cassert>
#include <cmath>

static bool near(double actual, double expected, double tolerance = 1e-10) {
    return std::abs(actual - expected) < tolerance;
}

int main() {
    const double length = 1.0; // Example Debye length in nm
    const double dielectric = 80.0; // Approximate dielectric constant of water near room temperature
    const double reference_prefactor = 138.935457644 / dielectric; // Coulomb prefactor divided by dielectric constant
    const double expected_energy = reference_prefactor * 0.3633005314492588; // exp(-1) - exp(-4)/4: unit charges, r = D = 1 nm, cutoff = 4 nm.
    const double expected_force = reference_prefactor * 0.7357588823428847; // 2 * exp(-1): unit charges, r = D = 1 nm.

    // Like charges with expected positive energy
    assert(near(debye_huckel_potential(1.0, 1.0, 1.0, length, dielectric), expected_energy));
    // Like charges repel with expected force
    assert(near(debye_huckel_force(1.0, 1.0, 1.0, length, dielectric), expected_force));
    // Opposite charges with expected negative energy
    assert(near(debye_huckel_potential(1.0, 1.0, -1.0, length, dielectric), -expected_energy));
    // Opposite charges attract with the expected force
    assert(near(debye_huckel_force(1.0, 1.0, -1.0, length, dielectric), -expected_force));
    // Shifted potential is zero at the paper's 4 nm cutoff
    assert(near(debye_huckel_potential(4.0, 1.0, 1.0, length, dielectric), 0.0));
    // Energy is zero beyond the cutoff, at 4.01 nm
    assert(debye_huckel_potential(4.01, 1.0, 1.0, length, dielectric) == 0.0);
    // Force is zero beyond the cutoff
    assert(debye_huckel_force(4.01, 1.0, 1.0, length, dielectric) == 0.0);
    // Force agrees with the negative numerical derivative of the energy
    const double step = 1e-6; 
    double slope = -(debye_huckel_potential(1.0 + step, 1.0, -1.0, length, dielectric) - debye_huckel_potential(1.0 - step, 1.0, -1.0, length, dielectric)) / (2 * step);
    assert(near(slope, -expected_force, 1e-9));
    return 0;
}
