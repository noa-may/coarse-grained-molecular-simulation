#pragma once

#include "protein.hpp"
#include "forces.hpp"
#include"boundary.hpp"

#include <array>

//we will be implementing the velocity verlet integration, which is preferred
//for molecular dynamics simulation

//acceleration is not a member variable of residue, whereas velocity and position are
std::array<double, 3> calc_acceleration();

void calc_velocity();

void calc_half_step_velocity();

void calc_new_position();

void integration_step();
