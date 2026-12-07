
#include "PDFCanvas.h"
#include "MakeTGraph.h"
#include "fit_TH3D_slices.h"
#include "TAxisIterator.hpp"

#include <APEX/EventData.hpp>
#include <APEX/run_parameters.h>
#include <APEX/S2Event.h>
#include <APEX/EventHandler.h>
#include <APEX/S2Hit.h>
#include <APEX/units.h> 
#include <APEX/VDC/Track.h>
#include <APEX/VDC/HitGroup.h>
#include <APEX/VDC/Hit.h>
#include <APEX/VDC.h>
// analysis uitls
//#include <analysis_utils/ROOT/MakeTGraph.hpp> 
// fmt
#include <fmt/format.h>
#include <fmt/printf.h> 
// ROOT
#include <ROOT/RDataFrame.hxx>
#include <ROOT/RVec.hxx>
#include <Math/ProbFunc.h> 
#include <TH2D.h> 
#include <TF1.h>
#include <TCanvas.h>
#include <TPad.h> 
#include <TGraph.h>
#include <TStyle.h> 
#include <TLine.h> 
#include <TLegend.h> 
// stdlib
#include <string> 
#include <vector> 
#include <utility> 
#include <concepts> 
#include <span> 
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

/// @brief This drift-model is a skew-normal distribution, with a linear slope for large drift distances.
/// @param pars parameters of the model, in the order:
///   - t0_m1: drift-time offset for slope=1, w=0
///   - t0_m2: drift-time offset for slope=2, w=0
///   - t1_m1: drift-time offset for slope=1, w=w1
///   - t1_m2: drift-time offset for slope=2, w=w1
///   - s0: drift-time width for w=0
///   - s1: drift-time width for w=w1
///   - alpha0: skewness parameter for w=0
///   - v: slope of linear drift-time vs. drift-distance for w>w1   
///   - w1: drift-distance at which the linear slope begins
/// @param w drift-distance 
/// @param tau drift-time
/// @param slope slope of the track (dw/dx)
/// @return probability density for finding the 'tau' on the interval [tau, tau+dtau] for a given drift-distance 'w' and track slope 'slope', given the parameters in 'pars'
double drift_model(const std::span<const double> pars, double w, double tau, double slope)
{
    // this is -2 ln(10^{-12}), an arbitrary minimum value which could never reasonably contribute to 
    // an overall 'p' constructed as a finite sum, distinct from zero. 
    // therefore, if the combination |(t - t_offset)/sigma|^2 is ever greater than this value, just return p = 0.; 
    static constexpr double minus_2_log_p_min = 55.2620; 

    static constexpr std::size_t n_pars = 9; 
    if (pars.size() != n_pars) throw std::invalid_argument(fmt::format(
        "<drift_model>: expected {} parameters, but got {}", n_pars, pars.size()
    ));

    static constexpr double slope0{1.}, slope1{2.};  
    double slope_interp = (slope - slope0)/(slope1 - slope0); 
    
    // extract the parameters 
    const double& t0_m1 = pars[0];
    const double& t0_m2 = pars[1];
    const double& t1_m1 = pars[2];
    const double& t1_m2 = pars[3];
    const double& s0 = pars[4];
    const double& s1 = pars[5];
    const double& alpha0 = pars[6];
    const double& v  = pars[7];
    const double& w1 = pars[8];

    double ww = w/w1; 
    
    // linear slope interpolation parameter
    double t0 = t0_m1 + slope_interp*(t0_m2 - t0_m1);
    double t1 = t1_m1 + slope_interp*(t1_m2 - t1_m1);
    double sigma    = s0 + (s1 - s0)*std::min(ww, 1.0);
    double alpha    = alpha0 * std::max(1. - ww, 0.); 

    const bool is_linear_region = (w >= w1);

    double t_offset = is_linear_region ? 
        (w - w1)*v + t1 : 
        t0 + (t1 - t0)*ww;

    double t = (tau - t_offset)/sigma;
    double arg = t*t; 
    
    // check to see if this probability is meaningfully distinct from 0. if it is not, return 0. 
    if (arg > minus_2_log_p_min) return 0.; 

    double Phi = is_linear_region ? 1. : 2. * ROOT::Math::normal_cdf(alpha*t);

    static const double norm = 1./std::sqrt(2.*3.14159265);

    double prob = Phi * std::exp(-0.5*t*t)*norm/sigma;

    /*fmt::print("<drift_model>: probability={:.4e} for w={:4.1f}, tau={:+5.1f}, slope={:5.3f} \n",
        //"with model params: t0_m1={:.3f}, t0_m2={:.3f}, t1_m1={:.3f}, t1_m2={:.3f}, s0={:.3f}, s1={:.3f}, alpha0={:.3f}, v={:.3f}, w1={:.3f}\n", 
        prob, w, tau, slope //, t0_m1, t0_m2, t1_m1, t1_m2, s0, s1, alpha0, v, w1
    );*/  
    
    if (prob != prob) throw std::runtime_error(fmt::format(
        "<drift_model>: probability is NaN for w={:.3f}, tau={:.3f}, slope={:.3f} \n"
        "with model params: t0_m1={:.3f}, t0_m2={:.3f}, t1_m1={:.3f}, t1_m2={:.3f}, s0={:.3f}, s1={:.3f}, alpha0={:.3f}, v={:.3f}, w1={:.3f}", 
        w, tau, slope, t0_m1, t0_m2, t1_m1, t1_m2, s0, s1, alpha0, v, w1
    ));

    // this is a skew-normal distribution, with offset t_offset, scale sigma, and skewness alpha.
    return prob;
}

void test_VDC_drift_calibs(std::string path, int run_number=4016, std::string path_outgraphic="plots/drift_time_vs_drift_dist")
{
    ROOT::EnableImplicitMT(); 

    ROOT::RDataFrame df("track_data", path); 

    auto canv_xpivot = new TCanvas; 
    canv_xpivot->Divide(2,1); 

    auto canv_x_reco = new TCanvas; 
    canv_x_reco->Divide(2,1);

    auto canv_slope = new TCanvas; 
    canv_slope->Divide(2,1); 

    auto canv_x_error = new TCanvas; 
    canv_x_error->Divide(2,1);

    auto canv_xpivot_vs_dt = new TCanvas; //("plots/xpivot_vs_dt.pdf"); 
    canv_xpivot_vs_dt->Divide(2,1); 

    auto canv_driftT_vs_driftW = new TCanvas; 
    canv_driftT_vs_driftW->Divide(2,1); 

    struct track_drift_data_t { double w,t,xpivot,slope; }; 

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

                Rv<track_drift_data_t> ret; 

                std::size_t n_hits{0};
                for_each_track(events, [&](const APEX::VDC::Track& track){
                    APEX::VDC::for_each_plane([&]<APEX::VDC::Plane P>(){ 
                        n_hits += static_cast<std::size_t>( track.GetGroup<P>().Nhits() ); 
                    }); 
                }); 

                ret.reserve(n_hits);

                int prev_wire = -1; 
                Rv<track_drift_data_t> buffer{}; 

                for_each_track(events, [&](const APEX::VDC::Track& track){
                    APEX::VDC::for_each_plane([&]<APEX::VDC::Plane P>(){

                        // get the number / position of the closest VDC wire 
                        const int plane = APEX::VDC::number<P>(); 

                        double x_int = track.GetIntercept<P>(); 
                        double slope = track.Slope<P>();

                        // compute track's distance to pivot wire
                        int pivot_wire_num = APEX::VDC::WireNum( is_RHRS, plane, x_int ); 
                        double dist_to_pivot_wire 
                            = APEX::VDC::WirePos( is_RHRS, APEX::VDC::number<P>(), pivot_wire_num ); 
                    
                        dist_to_pivot_wire = x_int - dist_to_pivot_wire; 

                        const auto& group = track.GetGroup<P>();  

                        for (const auto& hit : track.GetGroup<P>()) {

                            double x = hit.WirePos(); 

                            // drift-distance (we use 'w', because in uvw coords, the w-axis is normal to the uv-plane)
                            double w = std::fabs( slope*(x - x_int) );
                            double tau = hit.Time() - track.ToF<P>(x);  
                            ret.emplace_back( 
                                w/APEX::units::mm, 
                                tau/APEX::units::ns, 
                                dist_to_pivot_wire/APEX::units::mm, 
                                slope
                            );
                        }
                    }); 
                });     

                return ret; 
            }, {"events"})
            

            .Define("slope", [](const Rv<track_drift_data_t>& v){
                Rv<double> ret; ret.reserve(v.size()); 
                for (const auto& xx : v) ret.emplace_back(xx.slope); 
                return ret; 
            }, {"track_drift_data"})

            .Define("x_minus_x_pivot", [](const Rv<track_drift_data_t>& v){
                Rv<double> ret; ret.reserve(v.size()); 
                for (const auto& xx : v) ret.emplace_back(xx.xpivot); 
                return ret; 
            }, {"track_drift_data"})

            .Define("drift_w", [](const Rv<track_drift_data_t>& v){
                Rv<double> ret; ret.reserve(v.size()); 
                for (const auto& xx : v) ret.emplace_back(xx.w); 
                return ret; 
            }, {"track_drift_data"})

            .Define("drift_t", [](const Rv<track_drift_data_t>& v){
                Rv<double> ret; ret.reserve(v.size()); 
                for (const auto& xx : v) ret.emplace_back(xx.t);                                 
                return ret; 
            }, {"track_drift_data"});

        constexpr double wire_spacing_mm = APEX::VDC::kWireSpacing / APEX::units::mm; 

        auto hist_x_pivot = df_out  
            .Histo1D<Rv<double>>({
                "h_pviot", 
                Form("%sHRS - Track distance from nearest pivot-wire;x_{intercept} - x_{wire} (mm)",arm.c_str()), 200, 
                -wire_spacing_mm/2., +wire_spacing_mm/2.
            }, "x_minus_pivot"); 

        
        auto hist_slope = df_out  
            .Histo1D<Rv<double>>({
                "h_slope", 
                fmt::format("{}HRS - track slopes;dw/du or dw/dv",arm).c_str(), 200, 
                1., 2.
            }, "slope"); 

        auto hist_slope_xpivot = df_out  
            .Histo2D<Rv<double>>({
                "h_slope_xpivot", 
                fmt::format("{}HRS - track slopes;x_{{intercept}} - x_{{wire}} (mm);dw/du or dw/dv",arm).c_str(), 
                100, -wire_spacing_mm/2., +wire_spacing_mm/2.,
                100, 1., 2.
            }, "x_minus_x_pivot", "slope"); 

        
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
        
        auto hist_w_vs_t_vs_slope = df_out  
            .Histo3D<Rv<double>>({
                "h_w_t_slope", 
                Form(
                    "%sHRS - Drift-distance vs Drift-time (Rel. to t_{S2}, ToF corrected);"
                    "drift-distance (mm);"
                    "drift-time (rel. to S2-time) (ns);"
                    "slope", arm.c_str()), 
                80, 0., 20.,
                100, -50., 350,
                100, 1., 2. 
            }, "drift_w", "drift_t", "slope"); 
            
        // 3 axes for the above histogram 
        auto ax_w = hist_w_vs_t_vs_slope->GetXaxis(); 
        auto ax_t = hist_w_vs_t_vs_slope->GetYaxis(); 
        auto ax_m = hist_w_vs_t_vs_slope->GetZaxis(); 

    
        double slice_width = 0.25*APEX::units::mm; 
        double slice_spacing = 1.*APEX::units::mm; 
        int n_pts = 17; 
        PDFCanvas canv_drift_vs_slope(fmt::format("plots/{}HRS_{}_slope_vs_drift_behavior.pdf", arm, run_number)); 

        auto xax = hist_w_vs_t_vs_slope->GetXaxis(); 

        auto file = std::make_unique<TFile>(TString(fmt::format(
            "histos/{}HRS_{}_drift_behavior_vs_slope.root",arm, run_number)), 
            "RECREATE"
        ); 
        hist_w_vs_t_vs_slope->Write(); 


        // fit the 3d histogram 
        std::vector<slice_fit_detail::param_t> fit_params{
            {"t0_m1", -25., 5.}, 
            {"t0_m2", -25., 5.}, 
            {"t1_m1",  15., 5.}, 
            {"t1_m2",  15., 5.}, 
            {"s0",     10., 3.}, 
            {"s1",     10., 3.}, 
            {"alpha0",  0., 0.5}, 
            {"v",       22., 1.}, 
            {"w1",      2.5, 0.5}
        }; 

        APEX::EventHandler evt_handler(
            is_RHRS ? APEX::replay::kRHRS : APEX::replay::kLHRS, 
            31., run_number, nullptr, nullptr            
        );


        // draw w-slices of the slope-dependence of the drift model 
        for (const auto& [iw, w] : range_iterator(ax_w)) {
            ax_w->SetRange(iw,iw); 
            
            auto h_slice = dynamic_cast<TH2D*>(
                hist_w_vs_t_vs_slope->Project3D("yz")
            );
            
            h_slice->SetTitle(Form("%sHRS -- drift-distance range [%.2f mm, %.2f mm];Track slope dw/dv;Drift time (ns)",
                arm.c_str(),
                ax_w->GetBinLowEdge(iw), ax_w->GetBinUpEdge(iw)
            ));
            
            canv_drift_vs_slope()->cd(); 
            h_slice->Draw("col"); 

            //make a graph of the model's guess for the best drift-point
            /*std::vector<double> pts_slope, pts_tau; 
            for (int b=1; b<=h_slice->GetXaxis()->GetNbins(); b++) {
                double slope = h_slice->GetXaxis()->GetBinCenter(b); 
                double guess = evt_handler.Drift_T( xax->GetBinCenter(i)*APEX::units::mm, slope, 0 ); 
                pts_slope.emplace_back(slope);
                pts_tau.emplace_back(guess/APEX::units::ns); 
            }
            auto g = MakeTGraph(pts_slope, pts_tau); 
            g->SetLineColor(kRed);
            g->Draw("SAME"); */ 

            canv_drift_vs_slope.write_page(); 
        }


        auto f1d_drift_fit = new TF1("fcn_drift_fit", [](const double* X, const double* par){
            return par[11]*drift_model(std::span<const double>(par, 9), par[9], X[0], par[10]); 
        }, ax_t->GetXmin(), ax_t->GetXmax(), 12); 


        std::vector<double> starting_pars{
            -25., -25., 10., 10., 10., 10., +2.,  21., 2.5, 
            0., // w     - drift-distance
            0., // slope - track-slope 
            0.  // overall scale factor 
        }; 
        f1d_drift_fit->SetParameters(starting_pars.data()); 

        // draw w-slices of the drift model (all slope values)
        ax_w->SetRange(0,0); //reset the range of the x-axis
        double common_max = dynamic_cast<TH2D*>(hist_w_vs_t_vs_slope->Project3D("xy"))->GetMaximum();
        common_max = 30.; 
        PDFCanvas canv_w_vs_model(fmt::format("plots/{}HRS_{}_drift_vs_model.pdf", arm, run_number));
        gStyle->SetOptStat(0); 
        for (const auto& [iw, w] : range_iterator(ax_w)) {

            ax_w->SetRange(iw,iw); 

            f1d_drift_fit->SetParameter(9,  w); 
            f1d_drift_fit->SetParameter(10, 1.5);
            f1d_drift_fit->SetParameter(11, 1.); 

            const double slope_range = 0.075; 
            const EColor slope_colors[] = {kRed, kBlue}; 
            int i_slope=0; 

            auto legend = new TLegend(0.60,0.70, 0.90,0.90); 

            for (double slope : {1.2, 1.6}) {

                auto color = slope_colors[i_slope]; 

                double min_slope = slope - slope_range/2.; 
                double max_slope = slope + slope_range/2.; 

                //set the particular slope range
                ax_m->SetRange( 
                    ax_m->FindBin(min_slope), 
                    ax_m->FindBin(max_slope)
                ); 
                min_slope = ax_m->GetBinLowEdge(ax_m->FindBin(min_slope)); 
                max_slope = ax_m->GetBinUpEdge(ax_m->FindBin(max_slope)); 

                auto h_slice = dynamic_cast<TH1D*>(
                    hist_w_vs_t_vs_slope->Project3D("y")
                );
                canv_w_vs_model()->cd();
                h_slice->SetTitle(fmt::format("{}HRS -- drift-distance range [{:.2f} mm, {:.2f} mm];Drift time (ns);TDC hit frequency (arb. units)",
                    arm,
                    ax_w->GetBinLowEdge(iw), 
                    ax_w->GetBinUpEdge(iw)
                ).c_str());
                h_slice->Scale( ((double)ax_t->GetNbins()) / h_slice->Integral() ); 
                h_slice->SetMaximum( common_max );
                h_slice->SetMinimum(0.);
                h_slice->SetLineColor(color); 
                h_slice->SetLineStyle(kSolid);
                legend->AddEntry(
                    h_slice->DrawCopy(i_slope==0 ? "HIST" : "SAME HIST"), 
                    fmt::format("[{:.2f}, {:.2f}]",min_slope,max_slope).c_str()
                );

                //draw the TF1.
                // first, we need to scale the function properly:  
                double sum=0.; 
                for (const auto& [itau, bin_tau] : range_iterator(ax_t)) {

                    double pdf_val = f1d_drift_fit->Eval(bin_tau); 
                    sum += pdf_val;
                }
                // scale factor
                double scale_factor = h_slice->Integral() / sum; 
                f1d_drift_fit->SetParameter(11, scale_factor);
                f1d_drift_fit->SetLineColor(color);  
                f1d_drift_fit->SetLineStyle(kDotted); 
                f1d_drift_fit->DrawCopy("SAME"); 

                ++i_slope; 
            }
            
            auto line = new TLine(
                evt_handler.Drift_T( w*APEX::units::mm, 1.5, 0 )/APEX::units::ns, common_max,
                evt_handler.Drift_T( w*APEX::units::mm, 1.5, 0 )/APEX::units::ns, common_max
            );
            
            line->SetLineColor(kRed);
            line->Draw("SAME");

            legend->SetHeader("Track-Slope range"); 
            legend->Draw(); 
            canv_w_vs_model.write_page();
        }


        canv_xpivot->cd(is_RHRS ? 1 : 2);
        
        hist_x_pivot->SetMaximum( hist_x_pivot->GetMaximum()*1.3 ); 
        hist_x_pivot->SetMinimum( 0. ); 
        
        hist_x_pivot->DrawCopy(); 

        //construct the 'deformation plot' 
        std::vector<double> pts_x_reco, pts_x_corrected;

        //do an integral of the above hist
        
        xax = hist_x_pivot->GetXaxis(); 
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

        std::vector<double> pts_w, pts_t;
        for (int i=1; i<=hist_w_vs_t->GetXaxis()->GetNbins(); i++) {
            double slope = 1.5; 
            double w = hist_w_vs_t->GetXaxis()->GetBinCenter(i);  
            double t = evt_handler.Drift_T( w*APEX::units::mm, slope, 0 )/APEX::units::ns;
            pts_w.emplace_back(w);
            pts_t.emplace_back(t); 
        }
        hist_w_vs_t->DrawCopy("col"); 
        auto g = MakeTGraph(pts_w, pts_t);
        g->SetLineColor(kRed);
        g->Draw("SAME");

        canv_slope->cd(is_RHRS ? 1 : 2); 
        hist_slope_xpivot->DrawCopy("surf"); 

        /// @brief get y-slice of histogram from ymin to ymax (integration of y-axis from xmin to xmax)
        auto get_yslice = [](TH2* src, double ymin, double ymax){
            if (ymax <= ymin) {
                throw std::logic_error(fmt::format("in <get_yslice>: ymin ({}) <= ymax ({})",ymin,ymax)); 
            }
            auto yax = src->GetYaxis();
            int b0 = yax->FindBin(ymin); 
            int b1 = yax->FindBin(ymax);
            auto name = fmt::format("{}_slice_{}_{}", src->GetName(), b0,b1);   
            return src->ProjectionX(TString(name), b0, b1); 
        };

        //slice 1 
        auto slice1 = get_yslice(&(*hist_slope_xpivot), 1.2, 1.4); 
        auto slice2 = get_yslice(&(*hist_slope_xpivot), 1.4, 1.6); 
        auto slice3 = get_yslice(&(*hist_slope_xpivot), 1.6, 1.8); 

        std::array<EColor,3> colors = {kBlack, kBlue, kRed}; 
        int i=0;
        // scale each histogram by the same amount 
        for (auto slice : {slice1, slice2, slice3}) {
            // normalize each bin such that, if each bin had the exact same number of entries, they would all be re-scaled to 1.
            double norm_fact = slice->Integral() / ((double)slice->GetNbinsX()); 
            slice->Scale( 1./norm_fact ); 
            auto col = colors[i]; ++i; 
            slice->SetLineColor(col); 
            slice->SetMarkerColor(col); 
        }

        slice1->SetMaximum(1.5); 
        slice1->SetMinimum(0.);

        auto legend = new TLegend; 
        legend->AddEntry( slice1->DrawCopy("L X0"),  "[1.2, 1.4]" ); 
        legend->AddEntry( slice2->DrawCopy("SAME L X0"), "[1.4, 1.6]" );
        legend->AddEntry( slice3->DrawCopy("SAME L X0"), "[1.6, 1.8]" );
        legend->SetHeader("Track Slope");
        legend->Draw(); 
    }   

    //canv_xpivot->Print("plots/x_intercept_minus_x_pivot.pdf");
    //canv_xpivot_vs_dt->Print("plots/xpivot_vs_dt.pdf");
}

