#ifndef BOUNDARY_HPP
#define BOUNDARY_HPP

#include <array>

// Represents a periodic simulation box
class SimulationBox {
public:
    std::array<double, 3> box_lengths;  // [L_x, L_y, L_z] in nm
    
    SimulationBox(double Lx = 10.0, double Ly = 10.0, double Lz = 10.0) {
        box_lengths[0] = Lx;
        box_lengths[1] = Ly;
        box_lengths[2] = Lz;
    }
};

#endif  // BOUNDARY_HPP

