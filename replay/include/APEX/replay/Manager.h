#ifndef APEX_replay_Manager_h
#define APEX_replay_Manager_h

#include <APEX/replay.h>
// ROOT headers
#include <RtypesCore.h> 
// stdlib headers
#include <string> 

namespace APEX
{
namespace replay
{

class Manager {
private: 

    // if this is <= 0, then we process all 
    Long64_t fMaxEventsToProcess{-1}; 

    // if this is '0', then use all available cpus concurrently 
    unsigned int fN_threads{0}; 

    int fArmMode{kBothArms}; 
    int fRunNumber{0}; 

    bool fDoEventDataOutput{false};

public: 
    //default ctor. 
    Manager(); 

    //we don't want anyone to make copies!!! (this deletes the copy-ctor)
    Manager(const Manager&) = delete; 
    Manager& operator=(const Manager&) = delete; 

    /// @brief Process a replay. throws std::runtime_error and quits on failure. 
    /// @param path_input absolute path to the input 'decoded' .root file. 
    /// @param stem_output 'stem' of the output repaly file. The final file output will be under the path [stem_output].[run-num].rawfile-[num].segment-[num].root 
    /// @param rawfile_number index of the rawfile (starts at 0)
    /// @param segment_number index of the rawfile 'segment' for rawfiles that had to be split into smaller pieces (starts at 0)
    int Process(const std::string& path_input, const std::string& stem_output, int rawfile_number, int segment_number);

    /// @brief 'true' = save output data in the APEX::EventData format (so an an entire S2Event can be reconstructed)
    void SetEventDataOutput(bool _v) { fDoEventDataOutput=_v; }
    
    /// @return 'true' = save output data in the APEX::EventData format (so an an entire S2Event can be reconstructed)
    bool DoEventDataOutput() const { return fDoEventDataOutput; }

    /// @brief Set the max. number of threads. true maximum is capped at number of threads available in slurm job / on machine. 
    /// @param n_threads max n. threads to run concurrently. 0 = use all available concurrent threads 
    void SetMaxNThreads(unsigned int n_threads=0);

    /// @brief Set max number of events to process. This can only be done in single-thread mode, and if its called, it sets the max number of threads to 1. 
    /// @param max_events 
    void SetMaxEventsToProcess(Long64_t max_events); 

    /// @brief Set the 'arm mode' to use. 
    /// @param mode valid options are 'RHRS', 'LHRS', and 'both' 
    void SetArmMode(const std::string& mode); 

  
    /// @brief Set run number 
    void SetRunNumber(int run_number) { fRunNumber=run_number; }
}; 

}
}

#endif
