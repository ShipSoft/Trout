// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "detectors/spectrometer/seeding.hpp"

#include "io/StrawTiming.hpp"

#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Definitions/Units.hpp>

#include <algorithm>
#include <cmath>
#include <utility>

namespace SHiP::trout {

std::vector<SeedHitPair> find_seeds(
    std::span<SpectrometerMeasurements::Measurement const> measurements,
    std::span<ActsExamples::Index const> station1, std::span<ActsExamples::Index const> station2,
    TimeRange const& seedRangeNs, double seedTimeCutNs) {
    // Only seed from station-1 hits near what this window owns: the rest
    // are seeded by the windows owning them (resolve_tracks keeps each
    // track only in its owner), and seeding them here too would just
    // repeat the CKF work in every overlapping window.
    double const seedLo = seedRangeNs.lo * Acts::UnitConstants::ns;
    double const seedHi = seedRangeNs.hi * Acts::UnitConstants::ns;
    std::vector<ActsExamples::Index> hits1;
    for (auto const index : station1) {
        double const t = measurements[index].time;
        if (t >= seedLo && t < seedHi) {
            hits1.push_back(index);
        }
    }

    // Station-2 hits as (time, index), sorted by time, so each station-1
    // hit's partners are one range: a seed has |(t2 - t1) - d/c| <= cut,
    // with d the distance between the hits, d >= 0 and (given the forward
    // cut) d/c <= F (kStrawMaxFlightNs), so t2 - t1 lies in
    // [-cut, F + cut]. Searching only that range finds the same seeds as
    // trying every pair.
    std::vector<std::pair<double, ActsExamples::Index>> hits2;
    hits2.reserve(station2.size());
    for (auto const index : station2) {
        hits2.emplace_back(measurements[index].time, index);
    }
    std::ranges::sort(hits2);

    double const cut = seedTimeCutNs * Acts::UnitConstants::ns;
    double const maxFlight = kStrawMaxFlightNs * Acts::UnitConstants::ns;
    std::vector<SeedHitPair> seeds;
    for (auto const i1 : hits1) {
        auto const& m0 = measurements[i1];
        for (auto it = std::ranges::lower_bound(hits2, m0.time - cut, {},
                                                &std::pair<double, ActsExamples::Index>::first);
             it != hits2.end() && it->first <= m0.time + maxFlight + cut; ++it) {
            auto const& m1 = measurements[it->second];
            Acts::Vector3 const delta = m1.global - m0.global;
            // In ACTS units c = 1, so the distance is the flight time at
            // beta = 1 and dt is the measured time difference minus it.
            double const dt = std::abs((m1.time - m0.time) - delta.norm());
            if (dt > cut) {
                continue;
            }
            if (delta.normalized().z() >= kMinForwardCosine) {
                seeds.push_back(SeedHitPair{.idx0 = i1, .idx1 = it->second});
            }
        }
    }
    return seeds;
}

}  // namespace SHiP::trout
