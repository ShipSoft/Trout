cmake_minimum_required(VERSION 3.21)
project(trout VERSION 0.4.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()

# -Wno-missing-field-initializers: phlex's product_selector is designed for
# partial designated initialization; the warning would fire on every use.
add_compile_options(-Wall -Wextra -Wno-missing-field-initializers)

# Ensure plugin modules retain DT_NEEDED entries for all linked libraries,
# even if no symbols are directly referenced at link time (e.g. ROOT
# dictionary-only dependencies like SHiPDataModel's collection proxies).
# Apple's linker has no --no-as-needed; its counterpart of --as-needed is
# -dead_strip_dylibs (in conda-forge's LDFLAGS), so drop that instead.
if(APPLE)
    foreach(flags CMAKE_SHARED_LINKER_FLAGS CMAKE_MODULE_LINKER_FLAGS)
        string(REPLACE "-Wl,-dead_strip_dylibs" "" ${flags} "${${flags}}")
    endforeach()
else()
    set(CMAKE_SHARED_LINKER_FLAGS
        "${CMAKE_SHARED_LINKER_FLAGS} -Wl,--no-as-needed"
    )
    set(CMAKE_MODULE_LINKER_FLAGS
        "${CMAKE_MODULE_LINKER_FLAGS} -Wl,--no-as-needed"
    )
endif()

# Dependencies
find_package(SHiPGeometry CONFIG REQUIRED)
find_package(SHiPGeometryService 0.6 CONFIG REQUIRED)
find_package(SHiPDataModel 0.7 REQUIRED)
find_package(SHiPFieldService 0.6.1 REQUIRED COMPONENTS MapIO ActsAdapter)
find_package(Acts 48 CONFIG REQUIRED)

find_package(Boost REQUIRED)
find_package(TBB REQUIRED)
find_package(spdlog REQUIRED)
find_package(phlex 0.4.1 REQUIRED)
find_package(
    ROOT
    REQUIRED
    COMPONENTS Core RIO Hist MathCore ROOTNTuple ROOTHistUtil
)

find_package(SHiPRandom 0.4 REQUIRED)

# Digitised (flat, record-per-hit) file reader plugin: a phlex source that
# provides the hits a time window at a time, and the driver that emits one
# "window" data cell per window of that source.
add_library(
    read_digitised_hits
    MODULE
    src/io/read_digitised_hits.cpp
    include/io/DigitisedTimeScan.hpp
    include/io/StrawTiming.hpp
    include/io/TimeWindow.hpp
)
target_include_directories(
    read_digitised_hits
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
)
target_link_libraries(
    read_digitised_hits
    PRIVATE
        phlex::module
        SHiP::DataModel
        ROOT::Core
        ROOT::RIO
        ROOT::ROOTNTuple
        spdlog::spdlog
)

# ACTS tracking-geometry resource plugin (builds Acts::TrackingGeometry for
# the straw-tube stations from the real SHiP geometry via SHiP::GeometryService)
add_library(acts_geometry_provider MODULE src/acts_geometry_provider.cpp)
target_link_libraries(
    acts_geometry_provider
    PRIVATE phlex::resource SHiP::GeometryService Acts::Core
)
target_include_directories(
    acts_geometry_provider
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
)

# ACTS magnetic-field resource plugin (loads the spectrometer's field map once
# and shares it as an Acts::MagneticFieldProvider resource, like
# acts_geometry_provider above)
add_library(acts_field_provider MODULE src/acts_field_provider.cpp)
target_link_libraries(
    acts_field_provider
    PRIVATE
        phlex::resource
        SHiP::FieldServiceMapIO
        SHiP::FieldServiceActsAdapter
        spdlog::spdlog
)
target_include_directories(
    acts_field_provider
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
)

# Passthrough plugin
add_library(passthrough MODULE src/passthrough.cpp)
target_link_libraries(passthrough PRIVATE phlex::module SHiP::DataModel)

# IP selection
add_library(ip_selector MODULE src/ip_selector.cpp)
target_link_libraries(ip_selector PRIVATE phlex::module SHiP::DataModel)

# The parts of the spectrometer tracking that need neither phlex nor a
# tracking geometry: free functions on a window's measurements. An object
# library, so its objects are compiled once and linked straight into the
# plugin and the unit tests. Built position independent for the plugin.
add_library(
    trout_tracking
    OBJECT
    src/detectors/spectrometer/seeding.cpp
    include/detectors/spectrometer/seeding.hpp
    src/detectors/spectrometer/track_candidates.cpp
    include/detectors/spectrometer/track_candidates.hpp
)
set_target_properties(trout_tracking PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(
    trout_tracking
    PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include"
)
target_link_libraries(trout_tracking PUBLIC SHiP::DataModel Acts::Core)

# Pattern recognition + track finding, split into phlex-native
# prepare/unfold/fit stages so per-seed fitting is parallelized by the
# framework. One file per pipeline stage — spectrometer_tracking.cpp just
# wires prepare_measurements/generate_seeds/fit_seed together; see its
# header comment for the stage breakdown.
add_library(
    spectrometer_tracking
    MODULE
    src/detectors/spectrometer/spectrometer_tracking.cpp
    src/detectors/spectrometer/prepare_measurements.cpp
    include/detectors/spectrometer/prepare_measurements.hpp
    src/detectors/spectrometer/generate_seeds.cpp
    include/detectors/spectrometer/generate_seeds.hpp
    src/detectors/spectrometer/fit_seed.cpp
    include/detectors/spectrometer/fit_seed.hpp
    src/detectors/spectrometer/resolve_tracks.cpp
    include/detectors/spectrometer/resolve_tracks.hpp
    src/detectors/spectrometer/tracking_summary.cpp
    include/detectors/spectrometer/tracking_summary.hpp
    include/detectors/spectrometer/TrackCandidate.hpp
    include/io/StrawTiming.hpp
    include/io/TimeWindow.hpp
    include/PhlexModuleProxy.hpp
    include/detectors/spectrometer/WindowContext.hpp
    include/detectors/spectrometer/SpectrometerCkf.hpp
    include/detectors/spectrometer/SpectrometerMeasurements.hpp
    include/IndexSourceLink.hpp
    include/GeometryContainers.hpp
    include/acts_geometry_provider.hpp
    include/acts_field_provider.hpp
    src/detectors/spectrometer/HitUncertainty.cpp
    include/detectors/spectrometer/HitUncertainty.hpp
)
target_link_libraries(
    spectrometer_tracking
    PRIVATE
        phlex::module
        trout_tracking
        SHiP::DataModel
        Acts::Core
        SHiP::GeometryService
        spdlog::spdlog
)
target_include_directories(
    spectrometer_tracking
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
)

# Placeholder per-subdetector reconstruction plugins, all instantiating the
# shared identity_reco.hpp template with their hit type.
foreach(
    detector
    IN
    ITEMS upstream_tagger surround_tagger calorimeter timing_detector
)
    add_library(
        ${detector}_reco
        MODULE
        src/detectors/${detector}/${detector}_reco.cpp
        include/detectors/identity_reco.hpp
    )
    target_link_libraries(
        ${detector}_reco
        PRIVATE phlex::module SHiP::DataModel
    )
    target_include_directories(
        ${detector}_reco
        PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
    )
endforeach()

# Reconstruction output module plugin
add_library(
    rec_output_module
    MODULE
    src/io/rec_output_module.cpp
    include/HistoFileService.hpp
    include/detectors/multiplicity_histogrammer.hpp
    include/detectors/calorimeter/calorimeter_histogrammer.hpp
    include/detectors/spectrometer/SpectrometerHistogrammer.hpp
    include/detectors/surround_tagger/surround_tagger_histogrammer.hpp
    include/detectors/timing_detector/timing_detector_histogrammer.hpp
    include/detectors/upstream_tagger/upstream_tagger_histogrammer.hpp
    include/io/typed_rntuple_writer.hpp
)
target_include_directories(
    rec_output_module
    PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}/include"
        "${CMAKE_CURRENT_SOURCE_DIR}/include/io"
)
target_link_libraries(
    rec_output_module
    PRIVATE
        phlex::module
        SHiP::DataModel
        SHiP::DataModelIO
        ROOT::Hist
        ROOT::RIO
        ROOT::ROOTHistUtil
        ROOT::ROOTNTuple
        Boost::headers
        spdlog::spdlog
)
# Recorded in each output's provenance (include/io/provenance_on_close.hpp).
target_compile_definitions(
    rec_output_module
    PRIVATE TROUT_VERSION="${PROJECT_VERSION}"
)

# Smoke-test input generator (build-only, not installed)
add_executable(make_test_input tools/make_test_input.cpp)
target_include_directories(
    make_test_input
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
)
target_link_libraries(
    make_test_input
    PRIVATE
        SHiP::DataModel
        SHiP::DataModelIO
        ROOT::RIO
        ROOT::ROOTNTuple
        TBB::tbb
        SHiP::Random
)

# Unit tests (ctest; build-only, not installed). resolve_tracks.cpp is
# compiled straight in, so its pure functions are tested without phlex
# running; the libraries are spectrometer_tracking's, for its headers.
enable_testing()
add_executable(
    test_resolve_tracks
    tests/test_resolve_tracks.cpp
    src/detectors/spectrometer/resolve_tracks.cpp
)
target_include_directories(
    test_resolve_tracks
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
)
target_link_libraries(
    test_resolve_tracks
    PRIVATE
        phlex::module
        SHiP::DataModel
        Acts::Core
        SHiP::GeometryService
        spdlog::spdlog
)
add_test(NAME resolve_tracks COMMAND test_resolve_tracks)

# The straw-tube time constants: header-only, so no libraries.
add_executable(test_straw_timing tests/test_straw_timing.cpp)
target_include_directories(
    test_straw_timing
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
)
add_test(NAME straw_timing COMMAND test_straw_timing)

# The CKF measurement selector (NearestInTimeGate): header-only, tested with
# a fake track state, so only the headers' libraries are needed.
add_executable(test_ckf_selector tests/test_ckf_selector.cpp)
target_include_directories(
    test_ckf_selector
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
)
target_link_libraries(test_ckf_selector PRIVATE SHiP::DataModel Acts::Core)
add_test(NAME ckf_selector COMMAND test_ckf_selector)

# The time windows: header-only, so no libraries.
add_executable(test_time_windowing tests/test_time_windowing.cpp)
target_include_directories(
    test_time_windowing
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
)
add_test(NAME time_windowing COMMAND test_time_windowing)

# The lag arithmetic the input scan and streamed reading share: header-only.
add_executable(test_time_lag tests/test_time_lag.cpp)
target_include_directories(
    test_time_lag
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include"
)
add_test(NAME time_lag COMMAND test_time_lag)

# Seeding and the checks on CKF candidates: free functions on hand-made
# measurements, so no phlex and no tracking geometry.
add_executable(test_seeding tests/test_seeding.cpp)
target_link_libraries(test_seeding PRIVATE trout_tracking)
add_test(NAME seeding COMMAND test_seeding)

add_executable(test_track_candidates tests/test_track_candidates.cpp)
target_link_libraries(test_track_candidates PRIVATE trout_tracking)
add_test(NAME track_candidates COMMAND test_track_candidates)

# Install
include(GNUInstallDirs)

set(PLUGIN_TARGETS
    read_digitised_hits
    acts_geometry_provider
    acts_field_provider
    passthrough
    ip_selector
    spectrometer_tracking
    upstream_tagger_reco
    surround_tagger_reco
    calorimeter_reco
    timing_detector_reco
    rec_output_module
)

install(TARGETS ${PLUGIN_TARGETS} LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY workflows/ DESTINATION share/trout/workflows)
