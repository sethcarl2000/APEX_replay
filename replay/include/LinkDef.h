#ifdef __CINT__

#pragma link off all globals;
#pragma link off all classes;
#pragma link off all functions;

#pragma link C++ struct APEX::EventData+;
#pragma link C++ struct APEX::EventData::CerenkovHit_t+;
#pragma link C++ struct APEX::EventData::S2Hit_t+;
#pragma link C++ struct APEX::EventData::VDCHit_t+;
#pragma link C++ struct APEX::EventData::VDCCluster_t+;
#pragma link C++ class std::vector<APEX::EventData::VDCHit_t>+;
#pragma link C++ class std::array<APEX::EventData::VDCHitCluster_t,4>+;
#pragma link C++ class ROOT::VecOps::RVec<APEX::EventData>+;

#endif 