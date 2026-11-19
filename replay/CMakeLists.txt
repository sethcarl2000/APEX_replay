
find_package(ROOT 6.36 REQUIRED COMPONENTS Core RIO Physics)
# Eigen3 lin. algebra library 
# find_package(Eigen3 5.0 REQUIRED)

#-------------------------------------------------------------------------------------------
#
#   Next, we're going to add the 'decode' libaray, which handles operations with CODA files
#
set(src_replay
# ---   Replay manager class
    Manager.cxx
# ---   User analysis classes (will be passed to a fro by the dataframe)
    user_analysis_classes/EventHandler.cxx
    user_analysis_classes/PidDetector.cxx
    user_analysis_classes/PidManager.cxx
    user_analysis_classes/ReactVertex.cxx
    user_analysis_classes/Cerenkov.cxx
    user_analysis_classes/RMatrixD.cxx
    user_analysis_classes/S2.cxx
    user_analysis_classes/S2Hit.cxx
    user_analysis_classes/S2Event.cxx
    user_analysis_classes/VDC/VDC.cxx
    user_analysis_classes/VDC/Track.cxx
    user_analysis_classes/VDC/HitGroup.cxx
# ---   Replay helper classes
    helpers/grid_search.cxx
    helpers/generate_S2_hits.cxx
    helpers/gen_coinc_events.cxx
    helpers/compute_trackdata.cxx
    helpers/gen_coinc_window_events.cxx
    helpers/generate_vdc_tracks_from_S2Event.cxx
    helpers/compute_track_error.cxx
    helpers/gen_rawtracks.cxx
    helpers/refine_track.cxx
    helpers/theta_phi_model.cxx
    helpers/group_vdc_hits.cxx
    helpers/gen_pid_data.cxx
    helpers/gen_pairs.cxx
    helpers/chamber_grid_search.cxx
    helpers/generate_all_tracks.cxx
    helpers/gen_react_vertex.cxx
)

set(headers_replay
# ---   replay manager 
    APEX/replay/Manager.h
# ---   replay header
    APEX/replay.h
# ---   run parameters 
    APEX/run_parameters.h
# ---   some unit definitions
    APEX/units.h
# ---   replay helpers
    APEX/replay/helpers.h
# --    misc. replay helpers
    APEX/replay/EventCounter.h
    APEX/replay/UniqueIDGenerator.h
# ---   user analysis classes 
    APEX/PmtData.h
    APEX/replay/EventCounter.h
    APEX/S2.h
    APEX/Cerenkov.h
    APEX/Cerenkov/Hit.h
    APEX/S2Hit.h
    APEX/S2Event.h
    APEX/ObjCollection.h 
    APEX/ReactVertex.h
    APEX/PidDetector.h
    APEX/EventHandler.h
    APEX/VDC.h
    APEX/VDC/Track.h
    APEX/VDC/HitGroup.h
    APEX/VDC/HitCluster.h
    APEX/VDC/ChamberPair.h
    APEX/VDC/Hit.h
    APEX/PidManager.h
# ---   misc. helpers
    RDFNodeAccumulator.h
    RMatrixD.h
# ---   eventdata, for saving data to files 
    APEX/EventData.hpp
)

include(GNUInstallDirs)
#include(PoddCMakeEnv)

# add the shared library 
add_library(APEX_replay SHARED ${src_replay})

# add the include dir
target_include_directories(APEX_replay 
    PUBLIC 
    "${CMAKE_CURRENT_SOURCE_DIR}/include"
)

# use debug 
target_compile_options(APEX_replay PRIVATE -g -Wall -Wextra)
option(DEBUG "Enable extra debug printing / compile flags" OFF)
if (DEBUG)
    target_compile_definitions(APEX_replay PRIVATE DEBUG)
endif()

# link against ROOT
target_link_libraries(APEX_replay PUBLIC ROOT::Core ROOT::RIO ROOT::ROOTDataFrame ROOT::MathCore ROOT::Physics APEX_utils)

root_generate_dictionary(
    G__APEX_replay ${headers_replay}
    MODULE APEX_replay
    LINKDEF ${CMAKE_CURRENT_SOURCE_DIR}/include/LinkDef.h 
)

