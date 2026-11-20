
#include "PDFCanvas.h"
#include "MakeTGraph.h"

#include <APEX/EventData.hpp>
#include <APEX/run_parameters.h>
#include <APEX/S2Event.h>
#include <APEX/units.h> 
#include <APEX/VDC/Track.h>
#include <APEX/VDC/HitGroup.h>
#include <APEX/VDC/Hit.h>
#include <APEX/VDC.h>
// ROOT
#include <ROOT/RDataFrame.hxx>
#include <ROOT/RVec.hxx>
#include <TH2D.h> 
#include <TCanvas.h>
#include <TPad.h> 
#include <TGraph.h>
#include <TLine.h> 
// stdlib
#include <string> 
#include <vector> 
#include <utility> 
#include <concepts> 
#include <type_traits>

template<typename T> using Rv = ROOT::VecOps::RVec<T>; 

// this 'concept' requires that the return type for a callable function is default-constructible (requirement for anything that's a branch of an RDataFrame)
// and also that the expression 'F' can be called with the 'operator()', which takes a track as an argument and returns type 'Ret' 
template<typename F> concept TrackCallable = 
    requires(F& f, const APEX::VDC::Track& track) { { f(track) }; }; 

template<TrackCallable F> 
//    requires TrackCallable<Ret,F>
void for_each_track(Rv<APEX::S2Event>& events, F&& expr) {

    for (auto& event : events) {
        event.RefereshEventPointers(); 
        const auto& track = *event.GetCollection<APEX::VDC::Track>().begin(); 
        expr(track); 
    }
    return; 
} 

void test_VDC_drift_calibs(std::string path, std::string path_outgraphic="plots/drift_time_vs_drift_dist")
{
    ROOT::EnableImplicitMT(); 

    ROOT::RDataFrame df("track_data", path); 

    auto canv_xpivot = new TCanvas; 
    canv_xpivot->Divide(2,1); 

    auto canv_x_reco = new TCanvas; 
    canv_x_reco->Divide(2,1);

    auto canv_x_error = new TCanvas; 
    canv_x_error->Divide(2,1);

    auto canv_xpivot_vs_dt = new TCanvas; //("plots/xpivot_vs_dt.pdf"); 
    canv_xpivot_vs_dt->Divide(2,1); 

    auto canv_driftT_vs_driftW = new TCanvas; 
    canv_driftT_vs_driftW->Divide(2,1); 

    for (const bool is_RHRS : {true, false}) {

        const std::string arm = is_RHRS ? "R" : "L";    

        const double dt_min = is_RHRS 
            ? APEX::run_parameters::TRK_R_Dt_offset - APEX::run_parameters::TRK_R_CUT_Dt*1.1
            : APEX::run_parameters::TRK_L_Dt_offset - APEX::run_parameters::TRK_L_CUT_Dt*1.1; 

        const double dt_max = is_RHRS 
            ? APEX::run_parameters::TRK_R_Dt_offset + APEX::run_parameters::TRK_R_CUT_Dt*1.1
            : APEX::run_parameters::TRK_L_Dt_offset + APEX::run_parameters::TRK_L_CUT_Dt*1.1; 

        auto df_out = df 

            //first, define S2 events
            .Define("events", [](const Rv<APEX::EventData>& v){
                Rv<APEX::S2Event> evts; evts.reserve(v.size()); 
                for (const auto& dat : v) evts.emplace_back(std::move( APEX::EventData::CopyEvent(dat) )); 
                return evts; 
            }, {arm+"_EventData"})

            // difference between a track's intercept, and the closest wire. 
            .Define("x_minus_pivot", [is_RHRS](Rv<APEX::S2Event>& events){

                Rv<double> ret; ret.reserve(events.size()*4); 

                for_each_track(events, [&](const APEX::VDC::Track& track){
                    APEX::VDC::for_each_plane([&]<APEX::VDC::Plane P>(){

                        double x = track.GetIntercept<P>(); 

                        // get the number / position of the closest VDC wire 
                        const int plane = APEX::VDC::number<P>(); 
                        int pivot_wire_num = APEX::VDC::WireNum( is_RHRS, plane, x ); 

                        double x_pivot = APEX::VDC::WirePos( is_RHRS, APEX::VDC::number<P>(), pivot_wire_num ); 
                        ret.emplace_back( (x - x_pivot)/APEX::units::mm );
                    }); 
                });     

                return ret; 
            }, {"events"})
            
            .Define("track_dt", [is_RHRS](Rv<APEX::S2Event>& events){
                Rv<double> ret; ret.reserve(events.size()*4); 
                for_each_track(events, [&](const APEX::VDC::Track& track){
                    for (int i=0; i<APEX::VDC::kN_planes; i++) ret.emplace_back(track.S2_t()/APEX::units::ns); 
                }); 
                return ret; 
            }, {"events"})

            .Define("track_drift_data", [is_RHRS](Rv<APEX::S2Event>& events){

                using wt_pair = std::pair<double,double>; 

                Rv<wt_pair> ret; 

                std::size_t n_hits{0};
                for_each_track(events, [&](const APEX::VDC::Track& track){
                    APEX::VDC::for_each_plane([&]<APEX::VDC::Plane P>(){ 
                        n_hits += static_cast<std::size_t>( track.GetGroup<P>().Nhits() ); 
                    }); 
                }); 

                ret.reserve(n_hits);

                for_each_track(events, [&](const APEX::VDC::Track& track){
                    APEX::VDC::for_each_plane([&]<APEX::VDC::Plane P>(){

                        // get the number / position of the closest VDC wire 
                        const int plane = APEX::VDC::number<P>(); 

                        double x_int = track.GetIntercept<P>(); 
                        double slope = track.Slope<P>();

                        const auto& group = track.GetGroup<P>();  

                        for (const auto& hit : track.GetGroup<P>()) {

                            double x = hit.WirePos(); 

                            // drift-distance (we use 'w', because in uvw coords, the w-axis is normal to the uv-plane)
                            double w = std::fabs( slope*(x - x_int) );
                            double tau = hit.Time() - track.ToF<P>(x);  
                            ret.emplace_back( w/APEX::units::mm, tau/APEX::units::ns );
                        }
                    }); 
                });     

                return ret; 
            }, {"events"})
            
            .Define("drift_w", [](const Rv<std::pair<double,double>>& v){
                Rv<double> ret; ret.reserve(v.size()); 
                for (const auto& [w, t] : v) ret.emplace_back(w); 
                return ret; 
            }, {"track_drift_data"})

            .Define("drift_t", [](const Rv<std::pair<double,double>>& v){
                Rv<double> ret; ret.reserve(v.size()); 
                for (const auto& [w, t] : v) ret.emplace_back(t); 
                return ret; 
            }, {"track_drift_data"});

        constexpr double wire_spacing_mm = APEX::VDC::kWireSpacing / APEX::units::mm; 

        auto hist_x_pivot = df_out  
            .Histo1D<Rv<double>>({
                "h_pviot", 
                Form("%sHRS - Track distance from nearest pivot-wire;x_{intercept} - x_{wire} (mm)",arm.c_str()), 200, 
                -wire_spacing_mm/2., +wire_spacing_mm/2.
            }, "x_minus_pivot"); 

        
        auto hist_xpviot_vs_dt = df_out  
            .Histo2D<Rv<double>>({
                "h_pviot", 
                Form("%sHRS - Track distance from nearest pivot-wire vs Dt;x_{intercept} - x_{wire} (mm);T_{S2} - (T_{VDC} + ToF_{VDC=>S2}) (ns)",arm.c_str()), 
                100, -wire_spacing_mm/2., +wire_spacing_mm/2.,
                100, dt_min/APEX::units::ns, dt_max/APEX::units::ns
            }, "x_minus_pivot", "track_dt"); 

        auto hist_w_vs_t = df_out  
            .Histo2D<Rv<double>>({
                "h_w_vs_t", 
                Form("%sHRS - Drift-distance vs Drift-time (Rel. to t_{S2}, ToF corrected);drift-distance (mm);drift-time (rel. to S2-time) (ns)",arm.c_str()), 
                100, 0.0, 22.5,
                100, -50., 400.
            }, "drift_w", "drift_t"); 

        

        canv_xpivot->cd(is_RHRS ? 1 : 2);
        
        hist_x_pivot->SetMaximum( hist_x_pivot->GetMaximum()*1.3 ); 
        hist_x_pivot->SetMinimum( 0. ); 
        
        hist_x_pivot->DrawCopy(); 

        //construct the 'deformation plot' 
        std::vector<double> pts_x_reco, pts_x_corrected;

        //do an integral of the above hist
        
        auto xax = hist_x_pivot->GetXaxis(); 
        double sum =0.; 
        const double dx = xax->GetBinWidth(1); 
        for(int i=1; i<=xax->GetNbins(); i++) {

            sum += hist_x_pivot->GetBinContent(i); 
            double x = xax->GetBinUpEdge(i); 
            pts_x_reco.emplace_back( x );
            pts_x_corrected.emplace_back( sum ); 
        }
        //now, normalize the pts_x_reco 
        for (auto& x : pts_x_corrected) {
            x = x * (wire_spacing_mm/sum) - (wire_spacing_mm/2.);
        }

        auto graph = MakeTGraph(pts_x_reco, pts_x_corrected); 
        canv_x_reco->cd(is_RHRS ? 1 : 2); 
        

        graph->SetTitle(Form("%sHRS - VDC Drift-model error;x_{reconstructed} - x_{pivot} (mm);x_{actual} - x_{pivot} (mm)",arm.c_str()));
        graph->Draw(); 
        auto line = new TLine(
            -wire_spacing_mm/2., -wire_spacing_mm/2., 
            +wire_spacing_mm/2., +wire_spacing_mm/2.
        );
        line->SetLineColor(kRed); 
        line->SetLineStyle(kDotted);
        line->Draw(); 
        
        auto pts_x_error = pts_x_reco; 
        for (size_t i=0; i<pts_x_reco.size(); i++) {
            pts_x_error[i] = (pts_x_corrected[i] - pts_x_reco[i])*1e3; 
        }
        graph = MakeTGraph(pts_x_reco, pts_x_error); 
        canv_x_error->cd(is_RHRS ? 1 : 2); 
        graph->SetTitle(Form("%sHRS - VDC Drift-model error;x_{reconstructed} - x_{pivot} (mm);x_{corrected} - x_{reconstructed} (#mum)",arm.c_str()));
        graph->Draw(); 
        line = new TLine(
            -wire_spacing_mm/2., 0., 
            +wire_spacing_mm/2., 0.
        );
        line->SetLineColor(kRed); 
        line->SetLineStyle(kDotted);
        line->Draw(); 

        canv_xpivot_vs_dt->cd(is_RHRS ? 1 : 2); 
        hist_xpviot_vs_dt->DrawCopy("col"); 

        canv_driftT_vs_driftW->cd(is_RHRS ? 1 : 2); 
        hist_w_vs_t->DrawCopy("col"); 
    }   

    //canv_xpivot->Print("plots/x_intercept_minus_x_pivot.pdf");
    //canv_xpivot_vs_dt->Print("plots/xpivot_vs_dt.pdf");
}

