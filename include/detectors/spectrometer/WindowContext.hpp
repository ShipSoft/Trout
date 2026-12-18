// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#pragma once

#include "SpectrometerCkf.hpp"
#include "SpectrometerMeasurements.hpp"
#include "io/TimeWindow.hpp"

#include <memory>

namespace SHiP::trout {

// Output of prepare_measurements, shared read-only by every seed spawned
// from the same time window.
struct WindowContext {
    std::shared_ptr<SpectrometerMeasurements> measurements;
    std::shared_ptr<SpectrometerCkf> ckf;
    TimeWindow window;
    // Station-1/station-2 seed coincidence, in ns (seed_time_cut_ns): how far
    // apart a pair's times may be after subtracting the flight time between
    // the hits. Carried here rather than given to generate_seeds directly
    // since phlex's unfold can't pass configuration to the SeedGenObject it
    // constructs. (The seed range needs no field: it follows from `window`
    // and kStrawSeedPadding, so generate_seeds computes it itself.)
    double seedTimeCut{0};
};

}  // namespace SHiP::trout
