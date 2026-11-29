//this will house the protein class and its member functions

#pragma once

#include <string> 
#include <vector>
#include <array>
#include <unordered_map>

//Residue struct---------------------------------------------------
struct Residue {
    char identity{};

    //mw
    double mass{};

    //q in units of elementary charge
    double charge{};

    //effective bead diameter (nm)
    double sigma{};

    //hydrophobicity interaction parameter
    double lambda{};

    //equilibrium bond length (nm)
    double bond_len{};

    //position, velocity, and force in x, y, and z directions
    //using array<double, 3> instead of vector<double> {0,0,0} because
    //array will prevent accidental dimension change
    std::array<double, 3> position{};
    std::array<double, 3> velocity{}; 
    std::array<double, 3> force{};

    //share lookup table for all residues
    static std::unordered_map<char, Residue> parameters;
    static void load_parameters(const std::string& filepath);

    //moving position, velocity, and acceleration functions to residue struct
    std::array<double, 3> calc_acceleration() const;
    
    void calc_velocity(double dt);
    
    void calc_half_step_velocity(double dt);
    
    void calc_new_position(double dt);

};

//Protein Class---------------------------------------------------
class Protein{
private: 
    std::string sequence;
    std::vector<Residue> residues;
    const std::array<double, 3>& origin = {0.0, 0.0, 0.0}

public:
    Protein(const std::string& sequence, const std::array<double, 3>& origin);

    void initialize_positions(std::array<double, 3>& origin);

    const std::string& get_sequence() const;

//immutable getter (can only read)
    const std::vector<Residue>& get_residues() const;

//mutable getter (can be changed outside the class)
    std::vector<Residue>& get_residues();


};
