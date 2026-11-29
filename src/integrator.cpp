#include "integrator.hpp"
#include "forces.hpp"

//VELOCITY VERLET

//ref protein so we can modify them, box is constant, others are constant params
void integration_step(
  Protein& protein_A, 
  Protein& protein_B, 
  const SimulationBox& box, 
  double dt, double debye_length, 
  double dielectric, 
  double rc){

  //declare the residue chain sequence of each protein
  std::vector<Residue>& chain_A = protein_A.get_residues();
  std::vector<Residue>& chain_B = protein_B.get_residues();

  //calc initial forces
  calculate_forces(
        protein_A, protein_B, box,
        debye_length, dielectric, rc
  );

  //update the half step velocity
  for (Residue& bead : chain_A) {
      bead.calc_half_step_velocity(dt);
      bead.calc_new_position(dt);
  }

  //update the positions using velocity
  for (Residue& bead : chain_B) {
      bead.calc_half_step_velocity(dt);
      bead.calc_new_position(dt);
  }

  //apply boundary conditions
  for (Residue& bead : chain_A) {
    bead.calc_half_step_velocity(dt);
    bead.calc_new_position(dt);
    wrap_position(bead.position, box);
  }

    for (Residue& bead : chain_B) {
    bead.calc_half_step_velocity(dt);
    bead.calc_new_position(dt);
    wrap_position(bead.position, box);
  }

  //recalculate forces and acceleration (new positions)
  calculate_forces(
      protein_A, protein_B, box,
      debye_length, dielectric, rc
  );

  //recalculate velocity
  for (Residue& bead : chain_A) {
      bead.calc_half_step_velocity(dt);
  }
  for (Residue& bead : chain_B) {
      bead.calc_half_step_velocity(dt);
  }
}
