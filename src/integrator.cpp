#include "integrator.hpp"
#include "utils.hpp"

#include <cmath>

//VELOCITY VERLET

//ref protein so we can modify them, box is constant, others are constant params
void velocity_verlet_step(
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
      wrap_position(bead.position, box);
  }

  //update the positions using velocity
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

//thermostat helper for langevin
void apply_thermostat(
    Residue& bead,
    double temperature,
    double friction,
    double dt,
    std::mt19937& rng,
    std::normal_distribution<double>& normal
) {
    constexpr double kB = 0.008314462618;

    double c = std::exp(-friction * dt);

    double sigma = std::sqrt(
        (kB * temperature / bead.mass) *
        (1.0 - c * c)
    );

    for (size_t i = 0; i < 3; i++) {
        bead.velocity[i] =
            c * bead.velocity[i] + sigma * normal(rng);
    }
}

//BAOAB Method, using langevin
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
    std::mt19937& rng,
    std::normal_distribution<double>& normal
) {
    calculate_forces(
        protein_A, protein_B, box,
        debye_length, dielectric, rc
    );

    for (Protein* protein : {&protein_A, &protein_B}) {

        for (Residue& bead : protein->get_residues()) {

            // B: Half-step velocity
            bead.calc_half_step_velocity(dt);

            // A: Half-step position
            bead.calc_new_position(0.5 * dt);

            // O: Langevin thermostat
            apply_thermostat(
                bead, temperature, friction,
                dt, rng, normal
            );

            // A: Half-step position
            bead.calc_new_position(0.5 * dt);

            // Periodic boundary conditions
            wrap_position(bead.position, box);
        }
    }

    // Recalculate forces
    calculate_forces(
        protein_A, protein_B, box,
        debye_length, dielectric, rc
    );

    // B: Final half-step velocity
    for (Protein* protein : {&protein_A, &protein_B}) {

        for (Residue& bead : protein->get_residues()) {
            bead.calc_half_step_velocity(dt);
        }
    }
}
