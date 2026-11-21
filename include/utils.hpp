//this is a utilities file, meaning it contains
//standalone functions that can be used regardless of class

//these are modelled after the calvados functions

#pragma once

#include <string>
#include <unordered_map>

#include "protein.hpp"



//sequence input and output
def read_fasta(const std::string& filepath);

ref write_fasta()


//sequence analysis
get_qs()

calc_mw()

calc_SCD()

calc_SHD()

//sequence manipulation
shuffle_str()
split_seq()

//this one would be our own new function to
//allocate the charges to all one side of the molecule
organize_charges()
