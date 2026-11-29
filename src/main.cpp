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
    // Define timestep and number of steps

    // Run simulation loop
    // Call integration_step() repeatedly
    
    return 0;
}
