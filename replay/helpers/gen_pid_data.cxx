

// APEX
#include <APEX/replay/helpers.h>
#include <APEX/EventHandler.h>
#include <APEX/PidManager.h>
#include <APEX/PidDetector.h>
#include <RDFNodeAccumulator.h>
#include <APEX/S2Event.h>
#include <APEX/VDC/Track.h>
#include <APEX/Cerenkov.h>
#include <APEX/Cerenkov/Hit.h>
#include <APEX/S2Hit.h>
#include <APEX/PmtData.h>
// ROOT 
#include <ROOT/RVec.hxx>
// stdlib
#include <cmath>
#include <string> 

namespace APEX
{
namespace replay
{
namespace helpers
{

namespace {

  constexpr int n_cerenkov_paddles = 10; 
  
}; 
  
void gen_pid_data(EArmMode arm_mode, RDFNodeAccumulator& rna, const PidManager* pid_manager)
{
  const bool is_RHRS = (arm_mode == kRHRS); 
  
  const std::string arm = is_RHRS ? "R" : "L"; 
  
  using rvecd = ROOT::VecOps::RVec<double>; 

  rna.Define(arm+"_cerenkov_hits", [is_RHRS](ROOT::RVec<S2Event>& events, const rvecd& adc, const rvecd& tdc) {
      
      //add only the hits that have non-null TDC times
      ROOT::RVec<Cerenkov::Hit> hits; hits.reserve(adc.size()); 

      auto& event = events.front(); 
      event.RefereshEventPointers();   

      for (std::size_t i=0; i<adc.size(); i++) {

        // TDC (relative to event's S2 hit time)
        double uncorrected_time = tdc[i]; 
        
        if ( std::fabs(uncorrected_time) > 1. ) continue;

        Cerenkov::Hit hit(
          is_RHRS, (int)i, adc[i], 
          uncorrected_time - event.S2Time()
        ); 

        bool is_associated = false; 
        
        for(auto& track : event.GetCollection<VDC::Track>()) {
          if (Cerenkov::is_track_associated(i, track)) { is_associated=true; break; }
        }

        if (is_associated) {
          hits.emplace_back( std::move(hit) );
        }
      }
      // save the hits in the event 
      event.fCerenkovHits = hits; 
      
      return hits;
      
    }, {arm+"_S2Events", arm+".cer.a_c", arm+".cer.t_c"});

  rna.DefineOutput(arm+"_cer_paddle", [](const ROOT::RVec<Cerenkov::Hit>& hits) {
    
    ROOT::RVec<int> v; v.reserve(hits.size());
    for (const auto& hit : hits) { v.push_back(hit.PMT()); }
    return v; 
  }, {arm+"_cerenkov_hits"}); 
  
  
  rna.DefineOutput(arm+"_cer_time", [](const ROOT::RVec<Cerenkov::Hit>& hits) {
    
    rvecd v; v.reserve(hits.size());
    for (const auto& hit : hits) { v.push_back(hit.Time()); }
    return v; 
  }, {arm+"_cerenkov_hits"}); 
    
  rna.DefineOutput(arm+"_cer_time_RMS", [](const ROOT::RVec<Cerenkov::Hit>& hits) {
    
    rvecd v; v.reserve(hits.size());
    for (const auto& hit : hits) { v.push_back(hit.T_RMS()); }
    return v; 
  }, {arm+"_cerenkov_hits"}); 
  
  rna.DefineOutput(arm+"_cer_adc", [](const ROOT::RVec<Cerenkov::Hit>& hits) {
      
    rvecd v; v.reserve(hits.size());
    for (const auto& hit : hits) { v.push_back(hit.ADC()); }
    return v; 
  }, {arm+"_cerenkov_hits"}); 

  //now, lets define the pre-shower & shower
  rna.DefineOutput(arm+"_ps_adc", [](const rvecd& v){ return v; },
		   {is_RHRS ? "R.ps.a_c" : "L.prl1.a_c"}); 
  
  rna.DefineOutput(arm+"_sh_adc", [](const rvecd& v){ return v; },
		   {is_RHRS ? "R.sh.a_c" : "L.prl2.a_c"}); 
  
}   

}
}
}
