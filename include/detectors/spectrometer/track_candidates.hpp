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

// What happened to the seeds of a window, or of a whole job, on their way to
// track candidates. Returned by fit_seed next to the candidates of every seed
// and summed over the job, so that no seed or CKF candidate is dropped
// without being accounted for.
struct TrackingDiagnostics {
    std::uint64_t seeds{0};                     // Seeds looked at.
    std::uint64_t seeds_without_parameters{0};  // Seeds whose hit pair gives no track parameters.
    std::uint64_t ckf_candidates{0};            // Hit combinations the CKF found.
    std::uint64_t too_few_hits{0};              // CKF candidates with too few hits for a refit.
    std::uint64_t hit_outside_time_range{0};    // CKF candidates the selector should have excluded.
    std::uint64_t failed_fits{0};               // Refits that failed, non-finite results included.
    std::uint64_t non_finite_fits{0};    // Refits ACTS reported as good with non-finite results.
    std::uint64_t fitted_candidates{0};  // Successfully refitted candidates.

    bool operator==(TrackingDiagnostics const&) const = default;

    TrackingDiagnostics& operator+=(TrackingDiagnostics const& other) noexcept {
        seeds += other.seeds;
        seeds_without_parameters += other.seeds_without_parameters;
        ckf_candidates += other.ckf_candidates;
        too_few_hits += other.too_few_hits;
        hit_outside_time_range += other.hit_outside_time_range;
        failed_fits += other.failed_fits;
        non_finite_fits += other.non_finite_fits;
        fitted_candidates += other.fitted_candidates;
        return *this;
    }

    // Count a CKF candidate that was rejected for the given reason.
    void record(CandidateRejection rejection) noexcept {
        switch (rejection) {
            case CandidateRejection::too_few_hits:
                ++too_few_hits;
                break;
            case CandidateRejection::hit_outside_time_range:
                ++hit_outside_time_range;
                break;
        }
    }

    // Count a candidate that was refitted. `fitSucceeded` is what the refit
    // reported; the candidate's own status also reflects non-finite results.
    void record(TrackCandidate const& candidate, bool fitSucceeded) noexcept {
        if (candidate.fit.fit_status == 0) {
            ++fitted_candidates;
            return;
        }
        ++failed_fits;
        if (fitSucceeded) {
            ++non_finite_fits;
        }
    }

    // Every CKF candidate is rejected, fails its refit or is passed on.
    [[nodiscard]] bool adds_up() const noexcept {
        return ckf_candidates ==
               too_few_hits + hit_outside_time_range + failed_fits + fitted_candidates;
    }
};

}  // namespace SHiP::trout
