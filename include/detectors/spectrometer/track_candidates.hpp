// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// track_candidates.hpp — what fit_seed does with the hits the CKF found
//
// Free functions on the window's measurements. They don't depend on phlex or
// on a tracking geometry, so they can be called from a unit test.

#pragma once

#include "Index.hpp"
#include "SpectrometerMeasurements.hpp"
#include "TrackCandidate.hpp"

#include <SHiP/TrackFitResult.hpp>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>

namespace SHiP::trout {

// The spectrometer has 4 stations — demand a candidate use all of them
// before it's worth a refit. Most CKF candidates are landing at only 1-2
// hits (well under this), which is a strong sign the crude straight-line
// seed / nearest-measurement selector (see SpectrometerCkf.hpp) is picking
// up unrelated-track hits rather than that this cut is too strict.
inline constexpr std::size_t kMinHitsPerTrack = 4;

// A closed range of hit times, in ACTS units.
struct HitTimeRange {
    double lo{0};
    double hi{0};

    [[nodiscard]] bool contains(double t) const { return t >= lo && t <= hi; }
};

// The hit times a candidate seeded at `seedTime` (ACTS units, the station-1
// hit's time) may use: [s - HTS, s + F + HTS], see io/StrawTiming.hpp.
//
// The seed margins assume this range. The CKF gates on its predicted time,
// which follows the running q/p and can run past s + F, so the selector
// itself is limited to the range: a hit outside it can't be picked, nor
// displace an allowed one, so the seed finds the same candidates in every
// window that seeds it.
[[nodiscard]] HitTimeRange seed_hit_time_range(double seedTime);

// Why the hits the CKF found for a seed are not refitted.
enum class CandidateRejection : std::uint8_t {
    too_few_hits,            // fewer than kMinHitsPerTrack
    hit_outside_time_range,  // the CKF selector should have excluded the hit
};

// Whether the hits `hits` (indices into `measurements`) of a CKF candidate
// are worth a refit.
[[nodiscard]] std::expected<void, CandidateRejection> check_candidate_hits(
    std::span<ActsExamples::Index const> hits,
    std::span<SpectrometerMeasurements::Measurement const> measurements,
    HitTimeRange const& allowed);

// The candidate fit_seed hands to resolve_tracks: the refit result `fit` of
// the hits `hits`, their sorted ids, and the earliest hit time [ns] the
// candidate is assigned to a window by.
//
// ACTS can report a numerically diverged fit as a success; non-finite values
// make it a failed fit, which resolve_tracks ranks last and never writes.
[[nodiscard]] TrackCandidate make_track_candidate(
    SHiP::TrackFitResult fit, std::span<ActsExamples::Index const> hits,
    std::span<SpectrometerMeasurements::Measurement const> measurements);

}  // namespace SHiP::trout
