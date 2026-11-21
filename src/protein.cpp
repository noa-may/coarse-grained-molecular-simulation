//here we will put the implementation of the protein class method functions, taken from protein.hpp

#pragma once

#include protein.hpp

#include <string> 
#include <vector>
#include <array>


void Protein::initialize_positions(){
  
    //x position (y and z will be 0 in {x, 0, 0})
    double x = 0.0;

    for (Residue& residue : residues){
        residues.position = {x, 0.0, 0.0};

        residue += residue.bond_len;
    }
}

const std::string& Protein::get_sequence const(){
    return sequence;
}


const std::vector<Residue>& Protein::get_residues() const{
    return residues;
}

