
#include "protein.hpp"
#include "integrator.hpp"

#include <cassert>
#include <cmath>
#include <iostream>

void test_velocity_verlet() {

    Residue bead;

    bead.mass = 2.0;
    bead.position = {0.0, 0.0, 0.0};
    bead.velocity = {0.0, 0.0, 0.0};
    bead.force = {4.0, 0.0, 0.0};

    double dt = 0.1;
    double tolerance = 1e-10;

    // First half-step velocity
    bead.calc_half_step_velocity(dt);

    assert(std::abs(bead.velocity[0] - 0.1) < tolerance);

    // Update position
    bead.calc_new_position(dt);

    assert(std::abs(bead.position[0] - 0.01) < tolerance);

    // Force remains constant for this test

    // Second half-step velocity
    bead.calc_half_step_velocity(dt);

    assert(std::abs(bead.velocity[0] - 0.2) < tolerance);

    std::cout << "Velocity Verlet test passed!\n";
}

void test_full_integration_step() {

    // Create a controlled residue for testing
    Residue bead;
    bead.identity = 'A';
    bead.mass = 2.0;
    bead.sigma = 0.5;
    bead.charge = 0.0;
    bead.lambda = 0.0;
    bead.bond_len = 0.38;

    Residue::parameters['A'] = bead;

    // Initialize two single-residue proteins
    Protein protein_A("A", {9.8, 0.0, 0.0});
    Protein protein_B("A", {5.0, 5.0, 0.0});

    SimulationBox box(10.0, 10.0, 10.0);

    Residue& bead_A = protein_A.get_residues()[0];
    Residue& bead_B = protein_B.get_residues()[0];

    bead_A.velocity = {1.0, 0.0, 0.0};
    bead_B.velocity = {0.0, 0.0, 0.0};

    double dt = 0.5;
    double debye_length = 1.0;
    double dielectric = 80.0;
    double rc = 2.0;
    double tolerance = 1e-10;

    velocity_verlet_step(
        protein_A, protein_B, box,
        dt, debye_length, dielectric, rc
    );

    // Check wrapped position
    assert(std::abs(bead_A.position[0] - 0.3) < tolerance);

    // Check that velocity is unchanged
    assert(std::abs(bead_A.velocity[0] - 1.0) < tolerance);

    // Check that protein B has not moved
    assert(std::abs(bead_B.position[0] - 5.0) < tolerance);

    // Check that there are no forces
    for (int i = 0; i < 3; i++) {
        assert(std::abs(bead_A.force[i]) < tolerance);
        assert(std::abs(bead_B.force[i]) < tolerance);
    }

    std::cout << "Full integration step test passed!\n";
}

int main() {
    test_velocity_verlet();
    test_full_integration_step();
    
    return 0;
}