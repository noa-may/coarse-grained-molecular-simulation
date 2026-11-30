#pragma once

#include "protein.hpp"
#include "forces.hpp"
#include "boundary.hpp"

#include <array>
#include <random> //random number generator

//we will be implementing the velocity verlet integration, which is preferred
//for molecular dynamics simulation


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

//helper function for langevin, we need a thermostat function which follows the Ornstein Uhlenbeck equation (see equations)
void apply_thermostat(
    Residue& bead,
    double temperature,
    double friction,
    double dt,
    std::mt19937& rng,
    std::normal_distribution<double>& normal
);

