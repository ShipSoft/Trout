// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "detectors/spectrometer/track_candidates.hpp"

#include "io/StrawTiming.hpp"

#include <Acts/Definitions/Units.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace SHiP::trout {

HitTimeRange seed_hit_time_range(double seedTime) {
    return {.lo = seedTime - (kStrawHitTimeSelectionNs * Acts::UnitConstants::ns),
            .hi = seedTime +
                  ((kStrawMaxFlightNs + kStrawHitTimeSelectionNs) * Acts::UnitConstants::ns)};
}

std::expected<void, CandidateRejection> check_candidate_hits(
    std::span<ActsExamples::Index const> hits,
    std::span<SpectrometerMeasurements::Measurement const> measurements,
    HitTimeRange const& allowed) {
    if (hits.size() < kMinHitsPerTrack) {
        return std::unexpected{CandidateRejection::too_few_hits};
    }
    // Consistency check: the selector already enforces the range.
    if (std::ranges::any_of(
            hits, [&](auto const idx) { return !allowed.contains(measurements[idx].time); })) {
        return std::unexpected{CandidateRejection::hit_outside_time_range};
    }
    return {};
}

TrackCandidate make_track_candidate(
    SHiP::TrackFitResult fit, std::span<ActsExamples::Index const> hits,
    std::span<SpectrometerMeasurements::Measurement const> measurements) {
    TrackCandidate candidate{.fit = std::move(fit), .hitIds = {}};
    if (auto& f = candidate.fit;
        f.fit_status == 0 &&
        !(std::isfinite(f.chi2) && std::isfinite(f.q_over_p) && std::isfinite(f.phi) &&
          std::isfinite(f.theta) && std::isfinite(f.time))) {
        f.fit_status = 1;
    }

    // Owned by its earliest hit's time (see TrackCandidate); the fitted
    // times are in fit.fitted_measurements_t.
    double earliest = std::numeric_limits<double>::infinity();
    candidate.hitIds.reserve(hits.size());
    for (auto const idx : hits) {
        candidate.hitIds.push_back(measurements[idx].hitId);
        earliest = std::min(earliest, measurements[idx].time);
    }
    std::ranges::sort(candidate.hitIds);
    candidate.ownTime = earliest / Acts::UnitConstants::ns;
    return candidate;
}

}  // namespace SHiP::trout
