#ifndef APEX_Cerenkov_Hit_h
#define APEX_Cerenkov_Hit_h

#include <APEX/Cerenkov.h>
// stdlib
#include <string>
#include <stdexcept> 

namespace APEX
{
namespace Cerenkov
{

class Hit {
private: 

    bool fis_RHRS; 
    int fPMT_num; 
    double fADC, fTDC, fTime{0.}, fRMS{0.}; 

public: 

    Hit(bool is_RHRS, int pmt_num, double adc, double tdc)
        : fis_RHRS{is_RHRS}, fPMT_num{pmt_num}, fADC{adc}, fTDC{tdc} 
    {
        if (fPMT_num < 0 || fPMT_num >= N_pmts) {
            throw std::logic_error(
                "in <Cerenkov::Hit>: illegal PMT paddle index '"+std::to_string(fPMT_num)+"',"
                " valid range is: [0-"+std::to_string(N_pmts)+"]"
            ); 
        }

        const auto& [t, rms] = Cerenkov::t_corrected(fis_RHRS, fPMT_num, fADC, fTDC);
        fTime = t; 
        fRMS  = rms;  
    }; 

    int PMT() const { return fPMT_num; }

    double TDC() const { return fTDC; }
    double ADC() const { return fADC; }

    bool Is_RHRS() const { return fis_RHRS; }

    /// @return Corrected Time-of-arrival at cerenkov plane, accounting for individual PMT offsets & ADC walk-time corrections 
    double Time() const { return fTime; }
    
    /// @return Estimated RMS of 'Time()'. 
    double T_RMS()  const { return fRMS; }
}; 

}
}


#endif