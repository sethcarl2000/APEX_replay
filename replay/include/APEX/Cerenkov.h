#ifndef APEX_Cerenkov_h
#define APEX_Cerenkov_h

#include <APEX/units.h>
// stdlib 
#include <limits> 
#include <utility> 

namespace APEX
{

// we have to forward-declare this here to avoid circular 'includes'
namespace VDC { class Track; }

namespace Cerenkov
{   
    /// some misc. information for the S2 scintillator

    // number of paddles
    constexpr int N_pmts = 10; 

    // TDC resolution
    constexpr double TDC_resolution = 0.5 * units::ns; 

    /// @brief represents an invalid time measurement 
    const double nulltime = std::numeric_limits<double>::quiet_NaN(); 
 
    /// @return Z-position of Cerenkov PMT mirrors, TRANSPORT coordinates 
    inline double Z(bool is_RHRS) {
        return is_RHRS ? 248.5*units::cm : 245.0*units::cm; 
    }

    /// @brief Determine if track's projection onto the Cerenkov mirror plane is consistent with a given mirror
    /// @param is_RHRS 'true'=RHRS, 'false'=LHRS
    /// @param i_pmt PMT mirror number [0-9]
    /// @param x_cer, y_cer x & y position of track's intercept with the Cerenkov mirror plane 
    /// @return 'true' if a track's intercept with the cerenkov-mirror plane is likely associated with this track, 'false' otherwise. 
    bool is_track_associated(bool is_RHRS, int i_pmt, double x_cer, double y_cer); 

    /// @brief Determine if track's projection onto the Cerenkov mirror plane is consistent with a given mirror
    /// @param i_pmt PMT mirror number [0-9]
    /// @param track VDC track to check association
    /// @return 'true' if a track's intercept with the cerenkov-mirror plane is likely associated with this track, 'false' otherwise. 
    inline bool is_track_associated(int i_pmt, const APEX::VDC::Track& track); 

    /// @brief Determine corrected cerenkov paddle time 
    /// @param is_RHRS 'true'=RHRS, 'false'=LHRS
    /// @param i_pmt PMT mirror number [0-9]
    /// @param adc PMT ADC
    /// @param tdc PMT TDC (from Analyzer - not-totally-raw TDC time)
    /// @return [t, rms], where t -> corrected MLE (maximum-likelihood-estimate) of time-of-arrival at S2 mirror plane, and rms -> est. RMS of this value.  
    std::pair<double,double> t_corrected(bool is_RHRS, int i_pmt, double adc, double tdc); 

}
}


#endif