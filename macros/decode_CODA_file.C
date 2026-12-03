#ifndef decode_CODA_file_C
#define decode_CODA_file_C

#include <APEX/decode.h>
// ROOT
#include <Rtypes.h> 
// stdlib
#include <string> 


/// @brief Take a raw CODA-format file, and 'decode' it (put all data into a ROOT file)
/// @param path_CODA_file path to (input) CODA file
/// @param path_decode_file path to (output) decoded .root file 
/// @param first_event first physics to process (counted from start of file)
/// @param last_event last physics event to run (counted from start of file)
void decode_CODA_file(std::string path_CODA_file, std::string path_decode_file, Long64_t first_event=0, Long64_t last_event=1e7)
{
    using namespace APEX; 

    //init decoders
    decode::init_decoders(); 

    //execute the decoding 
    decode::decode_coda_file(path_CODA_file, path_decode_file, first_event, last_event); 
}

#endif