//this will be our main file where we: 
//import data (like the csv file)
//call our functions
//and write our output data

#include "simulation.hpp"
#include "boundary.hpp"
#include "utils.hpp"
#include "forces.hpp"
#include "protein.hpp"

int main() {

    // Load residue parameters
    Residue::load_parameters("data/residues.csv");

    // Create simulation box
    SimulationBox box{20.0, 20.0, 20.0};

    // Instantiate proteins at different positions
    Protein protein_A("AGLYS", {0.0, 0.0, 0.0});
    Protein protein_B("AGLYS", {0.0, 3.0, 0.0});

    // Define simulation parameters
    const double dt = 0.01; //timestep
    const double temperature = 300.0; //temp of thermostat
    const double gamma = 1.0; //friction

    const int num_steps = 10000;
    const int output_interval = 100;

    // Random number generator
    std::mt19937 rng(42); //use the same seed to get the same results
    

    // Run simulation loop
    // Call integration_step() repeatedly
    
    return 0;
}
