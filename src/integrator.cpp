#include "integrator.hpp"
#include "forces.hpp"

//VELOCITY VERLET

std::array<double, 3> calc_acceleration(const Residue& bead){

  std::array<double, 3> acceleration;

  for (int i = 0; i < 3; i++) {
      acceleration[i] = bead.force[i] / bead.mass;
  }
  
  return acceleration;
}

//velocity will modify the velocity memeber object of the reside so we reference it not const
//dt is the size of the timestep
void calc_velocity(Residue& bead, double dt){
  std::array<double, 3> acceleration = calc_acceleration(bead);
  
  for (int i = 0; i < 3; i++) {
      bead.velocity[i] += * dt * acceleration[i];
  }
}

//same as above
void calc_half_step_velocity(Residue& bead, double dt){

  std::array<double, 3> acceleration = calc_acceleration(bead);
  
  for (int i = 0; i < 3; i++) {
      bead.velocity[i] += 0.5 * dt * acceleration[i];
  }
}

//same as above
void calc_new_position(Residue& bead, double dt){
  for (int i = 0; i < 3; i++) {
      bead.position[i] += dt * bead.velocity[i];
  }
}

//ref protein so we can modify them, box is constant, others are constant params
void integration_step(
  Protein& protein_A, 
  Protein& protein_B, 
  const SimulationBox& box, 
  double dt, double debye_length, 
  double dielectric, 
  double rc){

  //calculate initial forces acting on the residues (sum of all forces on each bead)
  sum_forces = calculate_forces(protein_A, protein_B, box, debye_length, dielectric, rc);

  //declare the residue chain sequence of each protein
  std::vector<Residue>& chain_A = protein_A.get_residues();
  std::vector<Residue>& chain_B = protein_B.get_residues();

  //calculate acceleration with the force and mass

  //update the half step velocity

  //update the positions using velocity

  //apply boundary conditions

  //recalculate forces and acceleration (new positions)

  //recalculate velocity
  

};
