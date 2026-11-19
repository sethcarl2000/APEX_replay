#ifndef APEX_EventData_hpp
#define APEX_EventData_hpp

#include <APEX/replay.h> 
#include <APEX/VDC.h> 
#include <APEX/VDC/Hit.h>
#include <APEX/VDC/HitGroup.h>
#include <APEX/VDC/HitCluster.h>
#include <APEX/VDC/ChamberPair.h>
#include <APEX/VDC/Track.h>
#include <APEX/S2.h> 
#include <APEX/S2Event.h>
#include <APEX/EventHandler.h>
#include <APEX/ObjCollection.h>
#include <TObject.h>
// stdlib
#include <limits> 
#include <vector> 
#include <tuple> 
#include <stdexcept> 
#include <string>
#include <span> 
#include <iostream> 
#include <cstdio> 
#include <array> 

//#define DEBUG_EVDATA

namespace APEX 
{

struct EventData
{
    bool is_RHRS; ///< true=>RHRS, false=>LHRS
    int run_number; ///< run number for the current run
    double beam_current; ///< average beam current for the current run 

    static constexpr double nullval = std::numeric_limits<double>::quiet_NaN(); 

    /// @brief Raw data for the S2 hit in question. 
    struct S2Hit_t { 
        
        int paddle{-1};  ///< paddle index [0-15]
        
        double TDC_R{nullval}; ///< raw TDC time for Right PMT  
        double TDC_L{nullval}; ///< raw TDC time for Left PMT 
        double ADC_R{nullval}; ///< ADC for Right PMT 
        double ADC_L{nullval}; ///< ADC for Left PMT 
        double t_corrected{nullval}; ///< Corrected time-of-arrival at S2 plane
        double x_S2{nullval};  ///< center of S2 paddle. for twin-hit, it is the average of both adjacent paddle centers 
        double y_S2{nullval};  ///< y_S2, estimated based on difference between Right & Left PMT TDCs 
    }; 
    S2Hit_t S2_hit{}; 

    struct CerenkovHit_t {
        int pmt{-1}; ///< PMT index [0-9]
        
        double ADC{nullval}; ///< PMT ADC 
        double t_uncorrected{nullval}; ///< uncorrected real-time, relative to S2 hit time. 
    };
    std::vector<CerenkovHit_t> cerenkov_hits{}; 

    /// @brief Raw VDC hit data. we only include the group associated with a given track. 
    /// @tparam P VDC Plane: U1 V1 U2 V2 
    struct VDCHit_t {
        int wire{-1};   ///< VDC wire index: [0-367] for all planes    
        double TDC{nullval}; ///< raw TDC time for VDC hit  
    }; 

    struct VDCCluster_t {
        std::vector<VDCHit_t> hits{}; 
        double intercept{nullval}; 
    };

    std::array<VDCCluster_t, VDC::kN_planes> clusters; //{ {}, {}, {}, {} }; 

    // difference between the tracks timing determined by the VDC planes and the S2 hit time (corrected for time-of-flight)
    double track_dt{nullval}; 

    //______________________________________________________________________________
    /// @brief Construct an 'EventData' object, given an S2Event 
    /// @param event data to construct from 
    /// @return a filled-out 'EventData' struct 
    static EventData Construct(S2Event& event) 
    {
        EventData ret; 

        const bool is_RHRS = event.Is_RHRS(); 

#ifdef DEBUG_EVDATA
        std::printf(
            "<%s>: %sHRS, evt: %zu\n"
            "   n. tracks: %zu\n", 
            __func__, (is_RHRS?"R":"L"), event.GetID(),
            event.size<VDC::Track>() 
        ); 
        std::size_t i=0; 
        for (const auto& track : event.GetCollection<VDC::Track>()) {
            std::printf(
                "   track %2zu VDC hit counts per-plane:  ", i++
            );
            VDC::for_each_plane([&]<VDC::Plane P>(){ 
                std::printf("%s: %2i  ", VDC::plane_name<P>().c_str(), track.GetGroup<P>().Nhits());
            });
            std::cout << "\n"; 
        }
#endif
        // misc. information 
        ret.is_RHRS = event.Is_RHRS(); 
        ret.run_number = event.GetEventHandler().GetRunNumber(); 
        ret.beam_current = event.GetEventHandler().GetBeamCurrent(); 

        // fill out S2 hit 
        const auto S2_hit = event.GetS2Hit(); 
        ret.S2_hit = S2Hit_t{ 
            S2_hit.Paddle(), 
            S2_hit.TDC_R(),  
            S2_hit.TDC_L(),
            S2_hit.ADC_R(),
            S2_hit.ADC_L(),
            S2_hit.Time(), 
            (S2_hit.Is_twinHit() ? 0.5*( S2_hit.X() + S2_hit.GetTwin()->X() ) : S2_hit.X() ),
            (S2_hit.Is_twinHit() ? 0.5*( S2_hit.Y() + S2_hit.GetTwin()->Y() ) : S2_hit.Y() )
        };

        event.RefereshEventPointers(); 

        const auto& tracks = event.GetCollection<VDC::Track>(); 
        if (tracks.size() != 1) {
            throw std::runtime_error("in <EventData::Construct>: "
                "there are "+std::to_string(tracks.size())+" tracks in this event, but this fcn only supports "
                "event reco for exactly 1 track."
            ); 
        }
        const auto& track = *tracks.begin(); 

        // fill out clusters 
        VDC::for_each_plane([&ret,&track,&S2_hit]<VDC::Plane P>(){

            auto& cluster = ret.clusters[ VDC::number<P>() ]; 

            // fill out the cluster 
            const auto& group = track.GetGroup<P>(); 
            if (group.Nhits() < 1) {
                throw std::runtime_error("in <EventData::Construct>: "
                    "VDC::HitGroup with no hits encountered in VDC plane "+VDC::plane_name<P>()
                ); 
            }
            cluster.hits.reserve(group.Nhits()); 
#ifdef DEBUG_EVDATA
            std::printf("   %s-VDC hits: {wire / time}\n", VDC::plane_name<P>().c_str()); 
#endif   
            for (const auto& hit : group) {

                cluster.hits.emplace_back( hit.WireNum(), hit.Rawtime() ); 

#ifdef DEBUG_EVDATA
                std::printf("   {%3i / %+6.1f ns}\n", hit.WireNum(), hit.Time()/units::ns); 
#endif
            }
            // set the intercept 
            cluster.intercept = track.GetIntercept<P>();
        }); 

        // get timing difference between VDC and S2 
        ret.track_dt = track.S2_t(); 

        // copy the list of cerenkov hits
        ret.cerenkov_hits.reserve(event.fCerenkovHits.size()); 
        for (const auto& hit : event.fCerenkovHits) {
            ret.cerenkov_hits.emplace_back( hit.PMT(), hit.ADC(), hit.TDC() - S2_hit.Time() );
        }

        return ret; 
    }
    //______________________________________________________________________________

    //______________________________________________________________________________
    /// @brief Copy contents of an 'eventdata' struct into an S2 event
    /// @param source 
    /// @return dest - data from 'source' (EventData) copied into 'dest' (S2Event)  
    static S2Event CopyEvent(const EventData& src)
    {
        //
        const bool is_RHRS = src.is_RHRS; 

        const auto& S2_src = src.S2_hit; 
        S2Hit S2_hit(is_RHRS, 
            S2_src.paddle, 
            S2_src.TDC_R, S2_src.TDC_L, 
            S2_src.ADC_R, S2_src.ADC_L
        );

        //constrcut the 'template' EventHandler. 
        EventHandler temp(
            is_RHRS ? replay::kRHRS : replay::kLHRS, //is_RHRS ? kRHRS : kLHRS, 
            src.beam_current, //evt_template.GetBeamCurrent(), 
            src.run_number, //evt_template.GetRunNumber(),
            &S2_hit, &S2_hit
        ); 

        S2Event dest(src.is_RHRS, S2_hit, &temp);

        VDC::for_each_plane([&src,&dest,is_RHRS,&S2_hit]<VDC::Plane P>(){
 
            //VDC::HitGroup<P> group{}; 
            const auto& clust_src = src.clusters[ VDC::number<P>() ]; 

            const auto& hits_src = clust_src.hits; 

            std::vector<VDC::Hit<P>> hits; hits.reserve(clust_src.hits.size()); 

            for (const auto& data : hits_src) 
                hits.emplace_back(is_RHRS, data.wire, data.TDC, S2_hit.Time()); 

            std::span<const VDC::Hit<P>> hitspan{hits}; 
            VDC::HitGroup<P> group(hitspan);            
            
            // add the cluster & group to the Event
            dest.emplace<VDC::HitCluster<P>>(group, clust_src.intercept, 0.);
        });

        // add chamber pairs 
        VDC::for_each_chamber([&dest]<VDC::Chamber C>(){

            constexpr VDC::Plane U = VDC::get_U<C>(); 
            constexpr VDC::Plane V = VDC::get_V<C>(); 
            
            auto& clust_U = *dest.GetCollection<VDC::HitCluster<U>>().begin(); 
            auto& clust_V = *dest.GetCollection<VDC::HitCluster<V>>().begin(); 

            dest.emplace<VDC::ChamberPair<C>>( clust_U, clust_V ); 
        });

        //now, add the track 
        constexpr auto Lo = VDC::Chamber::Low; 
        constexpr auto Hi = VDC::Chamber::High; 

        auto& pair_lo = *dest.GetCollection<VDC::ChamberPair<Lo>>().begin(); 
        auto& pair_hi = *dest.GetCollection<VDC::ChamberPair<Hi>>().begin(); 

        dest.emplace<VDC::Track>( &dest, pair_lo, pair_hi ); 

        auto& track = *dest.GetCollection<VDC::Track>().begin();

        std::array<double,5> nudge{0., 0., 0., 0., src.track_dt};
        track.Nudge_params(nudge); 

        // copy cerenkov data
        dest.fCerenkovHits.reserve(src.cerenkov_hits.size()); 
        for (const auto& [pmt, ADC, t_uncorrected] : src.cerenkov_hits) {
            dest.fCerenkovHits.emplace_back( is_RHRS, pmt, ADC, t_uncorrected ); 
        }

        return dest; 
    }

    //ClassDef(EventData,1); 
};

// check to make sure it's default-constructible 
static_assert(std::is_default_constructible_v<EventData>); 
static_assert(std::is_copy_constructible_v<EventData>); 
static_assert(std::is_move_constructible_v<EventData>); 

}

#endif
