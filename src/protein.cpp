//here we will put the implementation of the protein class method functions, taken from protein.hpp


#include "protein.hpp"


#include <string> 
#include <vector>
#include <array>

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_map>


//residue member functions-------------------------------------------
 std::unordered_map<char, Residue> Residue::parameters;
//read residue params from csv
void Residue::load_parameters(const std::string& filepath) {

std::ifstream file(filepath);

    if(!file.is_open()){
        throw std::runtime_error("Could not open: " + filepath);
    }

    std::unordered_map<char, Residue> loaded_parameters;
    std::string line;

    //skip csv header
    std::getline(file, line);


    while(std::getline(file, line)){
        std::stringstream ss(line);
        std::string value;

        Residue residue;

        //one letter amino acid char
        std::getline(ss, value, ',');
        residue.identity = value.at(0);

        // Three-letter code (not stored)
        std::getline(ss, value, ',');

        // Molecular weight
        std::getline(ss, value, ',');
        residue.mass = std::stod(value);

        // Lambda
        std::getline(ss, value, ',');
        residue.lambda = std::stod(value);

        // Sigma
        std::getline(ss, value, ',');
        residue.sigma = std::stod(value);

        // Charge
        std::getline(ss, value, ',');
        residue.charge = std::stod(value);

        // Bond length
        std::getline(ss, value, ',');
        residue.bond_len = std::stod(value);

        loaded_parameters[residue.identity] = residue;
    }

    parameters = std::move(loaded_parameters);

}

//calc acceleration-----------------
std::array<double, 3> Residue::calc_acceleration() const {
    std::array<double, 3> acceleration;

    for (int i = 0; i < 3; i++) {
        acceleration[i] = force[i] / mass;
    }

    return acceleration;
}

//calc velocity-----------------
void Residue::calc_velocity(double dt) {
    std::array<double, 3> acceleration = calc_acceleration();

    for (int i = 0; i < 3; i++) {
        velocity[i] += dt * acceleration[i];
    }
}

//calc half velocity-----------------
void Residue::calc_half_step_velocity(double dt) {
    calc_velocity(0.5 * dt);
}

//calc new pos-----------------
void Residue::calc_new_position(double dt) {
    for (int i = 0; i < 3; i++) {
        position[i] += dt * velocity[i];
    }
}


//protein member functions-------------------------------------------
void Protein::initialize_positions(const std::array<double, 3>& origin){
  
    //x position (y and z will be 0 in {x, 0, 0})
    double x = origin[0];

    for (Residue& residue : residues){
        residue.position = {x, origin[1], origin[2]};

        x += residue.bond_len;
    }
}

const std::string& Protein::get_sequence() const{
    return sequence;
}

//immutable getter (read only and cant change memember variable)
const std::vector<Residue>& Protein::get_residues() const{
    return residues;
}

//mutable getter (can be changed outside the class)
std::vector<Residue>& Protein::get_residues(){
     return residues;
}


//protein object constructor--------------------------------
Protein::Protein(const std::string& input_sequence, const std::array<double, 3>& origin)
    : sequence(input_sequence) //inits the member variable sequence using the input argument
{
    for (char amino_acid : input_sequence){
        Residue residue = Residue::parameters.at(amino_acid);
        residues.push_back(residue);
    }

   //apply N-terminal and C-terminal charge corrections
    if (!residues.empty()) {
        residues.front().charge += 1.0;
        residues.back().charge -= 1.0;
    }

    initialize_positions(origin);
}
