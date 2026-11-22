
#include "boundary.hpp"

#include <cassert>
#include <iostream>
#include <cmath>

int main() {    
    // Test 1: Default SimulationBox creation
    std::cout << "Default SimulationBox creation" << std::endl;
    SimulationBox default_box;
    assert(default_box.box_lengths[0] == 10.0);
    assert(default_box.box_lengths[1] == 10.0);
    assert(default_box.box_lengths[2] == 10.0);
    std::cout << "Default box (10x10x10 nm) created correctly" << std::endl;
    
    // Test 2: Custom SimulationBox creation
    std::cout << "Custom SimulationBox creation" << std::endl;
    SimulationBox custom_box(5.0, 7.5, 12.0);
    assert(custom_box.box_lengths[0] == 5.0);
    assert(custom_box.box_lengths[1] == 7.5);
    assert(custom_box.box_lengths[2] == 12.0);
    std::cout << "Custom box (5x7.5x12 nm) created correctly" << std::endl;
    
    // Test 3: Box dimensions can be accessed
    std::cout << "Box dimension access" << std::endl;
    assert(default_box.box_lengths[0] > 0);
    assert(default_box.box_lengths[1] > 0);
    assert(default_box.box_lengths[2] > 0);
    std::cout << "All box dimensions are positive" << std::endl;

    return 0;
}
