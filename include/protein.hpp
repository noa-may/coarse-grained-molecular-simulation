//this will house the protein class and its member functions

#pragma once

#include <string> 
#include <vector>
#include <array>

//Residue struct---------------------------------------------------
struct Residue {
    char identity;

    double mass;
    double charge;
    double sigma;
    double lambda;

    //position, velocity, and force in x, y, and z directions
    std::array<double, 3> position;
    std::array<double, 3> velocity; 
    std::array<double, 3> force;

}

//Protein Class---------------------------------------------------
class Protein{
private: 
    std::string sequence;
    std::vector<Residue> residues;

public:
    Protein(const std::string& sequence);

    void initialize_positions();

    const std::string& get_sequence() const;
    const std::vector<Residue>& get_residues const;


}
