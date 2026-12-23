// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// seeding.hpp — pairs station-1 and station-2 hits into track seeds
//
// Free functions on the window's measurements. They don't depend on phlex or
// on a tracking geometry, so they can be called from a unit test.

#pragma once

#include "Index.hpp"
#include "SpectrometerMeasurements.hpp"
#include "io/TimeWindow.hpp"

#include <span>
#include <vector>

namespace SHiP::trout {

// A single seed's identity: two hit indices into the window's measurements
// (one at station 1, one at station 2). fit_seed rebuilds the actual
// BoundTrackParameters from them via makeSeedFromHitPair.
struct SeedHitPair {
    ActsExamples::Index idx0{0};
    ActsExamples::Index idx1{0};

    bool operator==(SeedHitPair const&) const = default;
};

// Minimum cos(angle from the beam/z axis) a station1->station2 pair's
// implied direction must have to be considered a plausible seed. With
// hundreds of hits per station in a busy window, blind time-coincidence
// pairing alone produces massive combinatorial background — diagnostics
// showed "seed" directions up to ~65 degrees off-axis, landing tens of
// meters away from station 3 (which is only ever a few meters across).
// 0.9 (~26 degrees half-angle) is a first-pass guess, not a measured
// acceptance cut — tighten or loosen based on how it affects yield.
inline constexpr double kMinForwardCosine = 0.9;

// The seeds of one window: every pair of a station-1 hit and a station-2 hit
// that is coincident in time and points forward.
//
//   measurements   the window's measurements; times in ACTS units.
//   station1,
//   station2       indices into `measurements` of the hits on each station.
//   seedRangeNs    only station-1 hits with a time in this range [ns] are
//                  seeded from. The window passes what it owns, widened by
//                  the seed margins (io/StrawTiming.hpp).
//   seedTimeCutNs  how far apart [ns] a pair's times may be after subtracting
//                  the flight time between the hits at the speed of light.
//
// The seeds come in the order of `station1`, and for one station-1 hit in the
// order of the station-2 hits' times, then indices.
[[nodiscard]] std::vector<SeedHitPair> find_seeds(
    std::span<SpectrometerMeasurements::Measurement const> measurements,
    std::span<ActsExamples::Index const> station1, std::span<ActsExamples::Index const> station2,
    TimeRange const& seedRangeNs, double seedTimeCutNs);

}  // namespace SHiP::trout
