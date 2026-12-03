#ifndef replay_decoded_file_C
#define replay_decoded_file_C

#include <APEX/replay/Manager.h>
// ROOT
#include <Rtypes.h> 
// stdlib
#include <string> 


/// @brief Take a raw CODA-format file, and 'decode' it (put all data into a ROOT file)
/// @param path_decoded_file path to (input) CODA file
/// @param path_replayed_file path to (output) decoded .root file 
/// @param max_events maximum number of events to process
void replay_decoded_file(int run_number, std::string path_decoded_file, std::string path_replayed_file, int rawfile=0, int segment=0, bool use_multithread=true)
{
    using namespace APEX; 

    replay::Manager mgr;
    
    mgr.SetRunNumber(run_number); 

    // save data in the 'EventData' format, so that S2Events can be directly reconstructed
    mgr.SetEventDataOutput(true);

    mgr.SetMaxNThreads(use_multithread ? 0 : 1);

    mgr.Process(path_decoded_file, path_replayed_file, rawfile, segment); 
}

#endif