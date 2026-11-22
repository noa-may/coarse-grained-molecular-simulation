#include "utils.hpp"
#include "boundary.hpp"

#include <cassert>
#include <iostream>
#include <cmath>
#include <Eigen/Dense>

int main() {
    SimulationBox box(10.0, 10.0, 10.0);
    
    // Periodic boundary conditions (no wraparound)
    std::cout << "PBC No wraparound (particles close)" << std::endl;
    Eigen::Vector3d pos1(1.0, 1.0, 1.0);
    Eigen::Vector3d pos2(1.5, 1.0, 1.0);
    Eigen::Vector3d sep = apply_periodic_boundary_conditions(box, pos1, pos2);
    assert(std::abs(sep(0) - 0.5) < 1e-10);
    assert(std::abs(sep(1) - 0.0) < 1e-10);
    assert(std::abs(sep(2) - 0.0) < 1e-10);
    std::cout << "Separation vector correct: (" << sep(0) << ", " << sep(1) << ", " << sep(2) << ")" << std::endl;
    
    // Test 2: Periodic boundary conditions wraparound in X
    std::cout << "PBC Wraparound in X direction" << std::endl;
    Eigen::Vector3d pos3(0.2, 0.0, 0.0);
    Eigen::Vector3d pos4(9.8, 0.0, 0.0);  // Should wrap to -0.2
    Eigen::Vector3d sep2 = apply_periodic_boundary_conditions(box, pos3, pos4);
    assert(std::abs(sep2(0) - (-0.4)) < 1e-10);  // 9.8 - 0.2 = 9.6, which wraps to -0.4
    std::cout << "Wraparound works correctly: " << sep2(0) << " nm" << std::endl;
    
    // Test 3: Minimum image distance - simple case
    std::cout << "Minimum image distance - close particles" << std::endl;
    Eigen::Vector3d pos5(2.0, 2.0, 2.0);
    Eigen::Vector3d pos6(2.6, 2.0, 2.0);
    double dist = minimum_image_distance(box, pos5, pos6);
    assert(std::abs(dist - 0.6) < 1e-10);
    std::cout << "Distance calculated correctly: " << dist << " nm" << std::endl;
    
    // Test 4: Minimum image distance - wraparound case
    std::cout << "Minimum image distance with wraparound" << std::endl;
    Eigen::Vector3d pos7(0.1, 5.0, 5.0);
    Eigen::Vector3d pos8(9.9, 5.0, 5.0);  // Closest image is -0.2
    double dist2 = minimum_image_distance(box, pos7, pos8);
    assert(std::abs(dist2 - 0.2) < 1e-10);
    std::cout << "Wraparound distance calculated correctly: " << dist2 << " nm" << std::endl;
    
    // Test 5: Minimum image vector
    std::cout << "Minimum image vector" << std::endl;
    Eigen::Vector3d pos9(1.0, 1.0, 1.0);
    Eigen::Vector3d pos10(1.5, 1.0, 1.0);
    Eigen::Vector3d vec = minimum_image_vector(box, pos9, pos10);
    assert(std::abs(vec(0) - 0.5) < 1e-10);
    assert(std::abs(vec(1) - 0.0) < 1e-10);
    assert(std::abs(vec(2) - 0.0) < 1e-10);
    std::cout << "Vector calculated correctly: (" << vec(0) << ", " << vec(1) << ", " << vec(2) << ")" << std::endl;
    
    // Test 6: Distance is norm of minimum image vector
    std::cout << "Distance equals norm of vector" << std::endl;
    double dist3 = minimum_image_distance(box, pos9, pos10);
    double vec_norm = minimum_image_vector(box, pos9, pos10).norm();
    assert(std::abs(dist3 - vec_norm) < 1e-10);
    std::cout << "Distance and vector norm match: " << dist3 << " nm" << std::endl;
    
    // Test 7: Wraparound in multiple dimensions
    std::cout << "PBC Wraparound in multiple dimensions" << std::endl;
    Eigen::Vector3d pos11(0.5, 0.5, 0.5);
    Eigen::Vector3d pos12(9.6, 9.6, 9.6);  // Should wrap to -0.4 in each dimension
    Eigen::Vector3d sep3 = apply_periodic_boundary_conditions(box, pos11, pos12);
    assert(std::abs(sep3(0) - (-0.9)) < 1e-10);
    assert(std::abs(sep3(1) - (-0.9)) < 1e-10);
    assert(std::abs(sep3(2) - (-0.9)) < 1e-10);
    std::cout << "Multi-dimensional wraparound works: (" << sep3(0) << ", " << sep3(1) << ", " << sep3(2) << ")" << std::endl;
    return 0;
}