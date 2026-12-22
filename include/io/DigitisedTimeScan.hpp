// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// DigitisedTimeScan.hpp — the first pass over a digitised-hit file's time
// columns, which read_digitised_hits' source runs once to cut the input into
// windows (TimeWindowing). Its driver takes the number of windows from that
// same source, so nothing else scans the file.
//
// It also holds each RNTuple's time padding: how much context around a
// window's owned slice that detector's reconstruction needs (see
// TimeWindow.hpp). These are fixed here in C++ on purpose, not workflow
// parameters.

#pragma once

#include "io/StrawTiming.hpp"
#include "io/TimeLag.hpp"
#include "io/TimeWindow.hpp"

#include <ROOT/RNTupleReader.hxx>
#include <ROOT/RNTupleView.hxx>

#include <SHiP/SimHit.hpp>
#include <SHiP/SimParticle.hpp>
#include <SHiP/detectors/CaloHit.hpp>
#include <SHiP/detectors/SBTHit.hpp>
#include <SHiP/detectors/StrawTubesHit.hpp>
#include <SHiP/detectors/TimeDetHit.hpp>
#include <SHiP/detectors/UBTHit.hpp>
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace SHiP::trout {

// Field holding each entry's time [ns]: digitised hits carry it in their
// RecHit, the sim types directly.
template <typename Hit>
constexpr char const* time_field = "hit.rec_hit.time";
template <>
constexpr char const* time_field<SHiP::SimHit> = "hit.time";
template <>
constexpr char const* time_field<SHiP::SimParticle> = "hit.time";

// What the first pass learns about one RNTuple's time column.
struct TimeScan {
    double min{std::numeric_limits<double>::infinity()};
    double max{-std::numeric_limits<double>::infinity()};
    // The most any entry is earlier than the latest entry before it.
    double max_lag{0.0};
};

// Adds every time to `slices`, unless that is null.
inline TimeScan scan_times(std::string const& input_file, std::string const& ntuple_name,
                           char const* field, TimeSlices* slices) {
    auto reader = ROOT::RNTupleReader::Open(ntuple_name, input_file);
    auto view = reader->GetView<double>(field);
    TimeScan scan;
    for (auto const i : reader->GetEntryRange()) {
        double const t = view(i);
        // A NaN time is in no window (every comparison is false) and is
        // skipped by min/max, so its hit would silently vanish; an infinite
        // one is in no slice (TimeSlices) or, +inf, owned by no window. Neither is a real hit time.
        if (!std::isfinite(t)) {
            throw std::runtime_error(
                std::format("read_digitised_hits: {} entry {} has time {} ns; hit times must be "
                            "finite",
                            ntuple_name, i, t));
        }
        // time_lag: the streamed reader computes it the same way (TimeLag.hpp).
        scan.max_lag = std::max(scan.max_lag, time_lag(scan.max, t));
        scan.min = std::min(scan.min, t);
        scan.max = std::max(scan.max, t);
        if (slices != nullptr) {
            slices->add(t);
        }
    }
    return scan;
}

// Time context each detector's reconstruction needs around a window's owned
// slice. The straw tubes need the most, for tracking (kStrawTubesPadding,
// io/StrawTiming.hpp). The other detectors have no reconstruction that looks
// beyond the owned slice yet, so they get exactly the owned slice.
inline constexpr TimePadding kNoPadding{};

// One RNTuple read from the input.
struct DigitisedNtuple {
    std::string name;
    char const* time_field;
    TimePadding padding;
    // Whether its times decide where there are windows. Only detector hits
    // do: truth (sim_hits, sim_particles) must not add windows. Truth away
    // from any detector hit lands in the window before it (or the first).
    bool sets_windows;
};

// The RNTuples read for a given configuration, with their time fields.
// Mirrors the fixed set of RNTuples HitRNTupleWriter writes in shannon's
// digitised_output_module.cpp — field name "hit" is constant for all of them
// (TypedHitWriter<Hit> always names its field "hit").
inline std::vector<DigitisedNtuple> digitised_ntuples(bool simulation, bool sim_particles) {
    std::vector<DigitisedNtuple> ntuples{{.name = "ubt_hits",
                                          .time_field = time_field<SHiP::UBTHit>,
                                          .padding = kNoPadding,
                                          .sets_windows = true},
                                         {.name = "sbt_hits",
                                          .time_field = time_field<SHiP::SBTHit>,
                                          .padding = kNoPadding,
                                          .sets_windows = true},
                                         {.name = "straw_tubes_hits",
                                          .time_field = time_field<SHiP::StrawTubesHit>,
                                          .padding = kStrawTubesPadding,
                                          .sets_windows = true},
                                         {.name = "calorimeter_hits",
                                          .time_field = time_field<SHiP::CaloHit>,
                                          .padding = kNoPadding,
                                          .sets_windows = true},
                                         {.name = "timing_detector_hits",
                                          .time_field = time_field<SHiP::TimeDetHit>,
                                          .padding = kNoPadding,
                                          .sets_windows = true}};
    if (simulation) {
        ntuples.push_back({.name = "sim_hits",
                           .time_field = time_field<SHiP::SimHit>,
                           .padding = kNoPadding,
                           .sets_windows = false});
    }
    if (simulation && sim_particles) {
        ntuples.push_back({.name = "sim_particles",
                           .time_field = time_field<SHiP::SimParticle>,
                           .padding = kNoPadding,
                           .sets_windows = false});
    }
    return ntuples;
}

struct InputTimeScan {
    std::map<std::string, TimeScan> per_ntuple;
    TimeScan all;  ///< Over the ntuples that set the windows only
    TimeWindowing windowing;
};

// Scans every RNTuple's time column (each one's max_lag is needed to choose
// how to read it) and makes the windows from those that set them.
inline InputTimeScan scan_input(std::string const& input_file,
                                std::vector<DigitisedNtuple> const& ntuples, double step_ns) {
    std::map<std::string, TimeScan> scans;
    TimeScan all;
    TimeSlices slices{step_ns};
    for (auto const& ntuple : ntuples) {
        auto const scan = scan_times(input_file, ntuple.name, ntuple.time_field,
                                     ntuple.sets_windows ? &slices : nullptr);
        scans[ntuple.name] = scan;
        if (!ntuple.sets_windows) {
            continue;
        }
        all.min = std::min(all.min, scan.min);
        all.max = std::max(all.max, scan.max);
    }
    if (all.min > all.max) {
        all.min = 0.0;  // no detector hits at all: one window covering everything
        all.max = 0.0;
    }
    return InputTimeScan{
        .per_ntuple = std::move(scans), .all = all, .windowing = TimeWindowing{slices}};
}

}  // namespace SHiP::trout
