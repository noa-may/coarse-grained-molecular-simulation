#pragma once

#include "integrator.hpp"

//VELOCITY VERLET

//ref protein so we can modify them, box is constant, others are constant params
void integration_step(
  Protein& protein_A, 
  Protein& protein_B, 
  const SimulationBox& box, 
  double dt, double debye_length, 
  double dielectric, 
  double rc){

  //calculate initial forces acting on the residues (sum of all forces on each bead)

  //calculate acceleration with the force and mass

  //update the half step velocity

  //update the positions using velocity

  //apply boundary conditions

  //recalculate forces and acceleration (new positions)

  //recalculate velocity
  

};
