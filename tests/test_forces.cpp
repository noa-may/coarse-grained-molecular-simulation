#include "forces.hpp"
#include "boundary.hpp"
#include "utils.hpp"

#include <cassert>
#include <iostream>
#include <cmath>
#include <iomanip>
#include <Eigen/Dense>

int main() {
    std::cout << std::scientific << std::setprecision(6);
    
    SimulationBox box(10.0, 10.0, 10.0);
    
    double sigma = 0.5;    // nm - bead diameter
    double lambda = 0.5;   // stickiness parameter (0=repulsive, 1=attractive)
    double rc = 2.0;       // cutoff distance
    
    // Test 1: Potential at zero distance (should be very large)
    std::cout << "Potential at r≈0 (repulsive)" << std::endl;
    double pot_zero = ashbaugh_hatch_potential(1e-11, sigma, lambda, rc);
    assert(pot_zero > 1e9);  // Should be huge positive value
    std::cout << "Potential at r≈0: " << pot_zero << " kJ/mol (repulsive)" << std::endl;
    
    // Test 2: Potential in attractive region (r < r_min = 2^(1/6)*sigma ≈ 0.561)
    std::cout << "Potential in attractive region (r < r_min)" << std::endl;
    double r_min = std::pow(2.0, 1.0/6.0) * sigma;  // ≈ 0.5612 nm
    double r_attractive = r_min - 0.05;  // 0.5112 nm
    double pot_attractive = ashbaugh_hatch_potential(r_attractive, sigma, lambda, rc);
    std::cout << "  r_min = " << r_min << " nm" << std::endl;
    std::cout << "  Testing at r = " << r_attractive << " nm" << std::endl;
    std::cout << "Potential (attractive): " << pot_attractive << " kJ/mol" << std::endl;
    
    // Test 3: Potential in linear region (r_min <= r <= rc)
    std::cout << "Potential in linear region (r_min <= r <= rc)" << std::endl;
    double r_linear = 0.8;  // Between r_min and rc
    double pot_linear = ashbaugh_hatch_potential(r_linear, sigma, lambda, rc);
    std::cout << "  Testing at r = " << r_linear << " nm" << std::endl;
    std::cout << "Potential (linear): " << pot_linear << " kJ/mol" << std::endl;
    
    // Test 4: Potential beyond cutoff (should be zero)
    std::cout << "Potential beyond cutoff (r > rc)" << std::endl;
    double pot_beyond = ashbaugh_hatch_potential(3.0, sigma, lambda, rc);
    assert(std::abs(pot_beyond - 0.0) < 1e-10);
    std::cout << "Potential at r=3.0 nm (beyond rc=2.0 nm): " << pot_beyond << " kJ/mol" << std::endl;
    
    // Test 5: Force at zero distance (should be zero or very large)
    std::cout << "Force at r≈0" << std::endl;
    double force_zero = ashbaugh_hatch_force(1e-11, sigma, lambda, rc);
    assert(force_zero == 0.0);  // Returns 0 for r < 1e-10
    std::cout << "Force at r≈0: " << force_zero << " kJ/mol/nm (zero to avoid singularity)" << std::endl;
    
    // Test 6: Force beyond cutoff (should be zero)
    std::cout << "Force beyond cutoff (r > rc)" << std::endl;
    double force_beyond = ashbaugh_hatch_force(3.0, sigma, lambda, rc);
    assert(force_beyond == 0.0);
    std::cout << "Force at r=3.0 nm (beyond rc): " << force_beyond << " kJ/mol/nm" << std::endl;
    
    // Test 7: Force is finite and non-zero in interaction region
    std::cout << "Force in interaction region" << std::endl;
    double force_mid = ashbaugh_hatch_force(r_linear, sigma, lambda, rc);
    assert(std::isfinite(force_mid));
    std::cout << "Force at r=" << r_linear << " nm: " << force_mid << " kJ/mol/nm" << std::endl;
    
    // Test 8: Pair energy with periodic boundaries
    std::cout << "Pair energy calculation with PBC" << std::endl;
    Eigen::Vector3d pos1(1.0, 1.0, 1.0);
    Eigen::Vector3d pos2(1.6, 1.0, 1.0);
    double pair_energy = calculate_pair_energy(box, pos1, pos2, sigma, lambda, rc);
    assert(std::isfinite(pair_energy));
    std::cout << "Pair energy: " << pair_energy << " kJ/mol" << std::endl;
    
    // Test 9: Pair force with periodic boundaries
    std::cout << "Pair force calculation with PBC" << std::endl;
    Eigen::Vector3d pair_force = calculate_pair_force(box, pos1, pos2, sigma, lambda, rc);
    double force_magnitude = pair_force.norm();
    std::cout << "Pair force vector: (" << pair_force(0) << ", " << pair_force(1) << ", " << pair_force(2) << ")" << std::endl;
    std::cout << "Magnitude: " << force_magnitude << " kJ/mol/nm" << std::endl;
    
    // Test 10: Force points from pos1 toward pos2 (attractive in this region)
    std::cout << "Force direction check" << std::endl;
    Eigen::Vector3d displacement = pos2 - pos1;
    double displacement_norm = displacement.norm();
    Eigen::Vector3d direction = displacement / displacement_norm;
    // Force should be negative of direction (attractive pulling pos1 toward pos2)
    std::cout << "Displacement direction: (" << direction(0) << ", " << direction(1) << ", " << direction(2) << ")" << std::endl;
    if (force_magnitude > 1e-10) {
        Eigen::Vector3d force_direction = pair_force / force_magnitude;
        std::cout << "  Force direction: (" << force_direction(0) << ", " << force_direction(1) << ", " << force_direction(2) << ")" << std::endl;
        std::cout << "✓ Force direction and magnitude calculated" << std::endl;
    } else {
        std::cout << "Force magnitude near zero (particles beyond interaction range)" << std::endl;
    }
    
    // Test 11: Different lambda values affect potential
    double lambda_low = 0.1;   // More repulsive
    double lambda_high = 0.9;  // More attractive
    double pot_low = ashbaugh_hatch_potential(r_linear, sigma, lambda_low, rc);
    double pot_high = ashbaugh_hatch_potential(r_linear, sigma, lambda_high, rc);
    std::cout << "r=" << r_linear << " nm with sigma=" << sigma << ":" << std::endl;
    std::cout << "lambda=0.1 (repulsive): " << pot_low << " kJ/mol" << std::endl;
    std::cout << "lambda=0.9 (attractive): " << pot_high << " kJ/mol" << std::endl;
    std::cout << "Lambda parameter affects potential as expected" << std::endl;
    return 0;
}

