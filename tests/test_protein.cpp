#include "protein.hpp"

#include <cassert>
#include <iostream>
#include <string>

#include <cmath> // For std::abs()

int main(){
    //load amino acid parameters before creating proteins
    Residue::load_parameters("data/residues.csv");

    //create a protein object with an input sequence
    Protein my_protein("ACD");

    //test 1: sequence stored correctly
    assert(my_protein.get_sequence() == "ACD");    
    //test 2: correct num of residues
    assert(my_protein.get_residues().size() == 3);

    //test 3: correct residue identities
    assert(my_protein.get_residues()[0].identity == 'A');
    assert(my_protein.get_residues()[1].identity == 'C');
    assert(my_protein.get_residues()[2].identity == 'D');

    //test 4: correct residue parameters - just testing alanine here
    const Residue& alanine = my_protein.get_residues()[0];

    assert(alanine.identity == 'A');
    assert(std::abs(alanine.mass - 71.07) < 1e-6);
    assert(std::abs(alanine.lambda - 0.274329796904) < 1e-6);
    assert(std::abs(alanine.sigma - 0.504) < 1e-6);
    assert(std::abs(alanine.charge - 0.0) < 1e-6);
    assert(std::abs(alanine.bond_len - 0.38) < 1e-6);


    //test 5: Repeated amino acids create separate residues
    Protein repeated("AAA");

    assert(repeated.get_residues().size() == 3);

    assert(repeated.get_residues()[0].identity == 'A');
    assert(repeated.get_residues()[1].identity == 'A');
    assert(repeated.get_residues()[2].identity == 'A');

    //each residue has its own initialized position
    assert(std::abs(repeated.get_residues()[0].position[0] - 0.00) < 1e-6);
    assert(std::abs(repeated.get_residues()[1].position[0] - 0.38) < 1e-6);
    assert(std::abs(repeated.get_residues()[2].position[0] - 0.76) < 1e-6);
    
    std::cout << "All protein tests passed!" << std::endl;

    return 0;
}