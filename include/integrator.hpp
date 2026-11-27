#pragma once

#include "protein.hpp"
#include "forces.hpp"
#include "boundary.hpp"

#include <array>
#include <random> //random number generator

//we will be implementing the velocity verlet integration, which is preferred
//for molecular dynamics simulation

//acceleration is not a member variable of residue, whereas velocity and position are
//reference a residue bead that wont be modified by acceleration
std::array<double, 3> calc_acceleration(const Residue& bead);

//velocity will modify the velocity memeber object of the reside so we reference it not const
//dt is the size of the timestep
void calc_velocity(Residue& bead, double dt);

//same as above
void calc_half_step_velocity(Residue& bead, double dt);

//same as above
void calc_new_position(Residue& bead, double dt);

//ref protein so we can modify them, box is constant, others are constant params
void velocity_verlet_step(
  Protein& protein_A, 
  Protein& protein_B, 
  const SimulationBox& box, 
  double dt, 
  double debye_length, 
  double dielectric, 
  double rc);

//added a langevin_step to mimic CALVADOS which uses a thermostat for the reaction
void langevin_step(
  Protein& protein_A,
  Protein& protein_B,
  const SimulationBox& box,
  double dt,
  double debye_length,
  double dielectric, 
  double rc,
  double temperature, 
  double friction,
  std::mt19937& rng, //mt199937 creates pseudorandom unsigned integers, uniform distribution
  std::normal_distribution<double>& normal // we need a random sample from a norm dist for the langevin equation
);

//langevin integrator helper functions
//friction force acting opposite to the velocity.
std::array<double, 3> calc_friction_force(
    const Residue& bead,
    double friction
);

//stochastic thermal force.
std::array<double, 3> calc_random_force(
    const Residue& bead,
    double temperature,
    double friction,
    double dt,
    std::mt19937& rng,
    std::normal_distribution<double>& normal
);
