// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// Unit test for what fit_seed does with the hits the CKF found
// (detectors/spectrometer/track_candidates.hpp): which candidates are worth
// a refit, and how a refit result becomes a TrackCandidate. The measurements
// are made by hand, so no tracking geometry is needed.

#include "detectors/spectrometer/track_candidates.hpp"
#include "io/StrawTiming.hpp"

#include <Acts/Definitions/Units.hpp>

#include <SHiP/TrackFitResult.hpp>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <print>
#include <string_view>
#include <vector>

namespace {

using SHiP::trout::CandidateRejection;
using SHiP::trout::check_candidate_hits;
using SHiP::trout::HitTimeRange;
using SHiP::trout::kMinHitsPerTrack;
using SHiP::trout::kStrawHitTimeSelectionNs;
using SHiP::trout::kStrawMaxFlightNs;
using SHiP::trout::make_track_candidate;
using SHiP::trout::seed_hit_time_range;
using Measurement = SHiP::trout::SpectrometerMeasurements::Measurement;
using ActsExamples::Index;

constexpr double kNs = Acts::UnitConstants::ns;

// Counts failed checks; each test is handed the one main owns.
struct Checker {
    int failures = 0;

    void operator()(bool ok, std::string_view what) {
        if (!ok) {
            ++failures;
            std::println(stderr, "FAIL: {}", what);
        }
    }
};

// A measurement with a time [ns] and an id. The functions read nothing else.
Measurement hit(double timeNs, std::uint64_t id) {
    Measurement m{};
    m.time = timeNs * kNs;
    m.hitId = id;
    return m;
}

SHiP::TrackFitResult goodFit() {
    SHiP::TrackFitResult fit;
    fit.fit_status = 0;
    fit.chi2 = 3.0;
    fit.q_over_p = 0.1;
    fit.phi = 0.2;
    fit.theta = 0.3;
    fit.time = 5000.0;
    return fit;
}

void test_the_seed_time_range(Checker& check) {
    auto const range = seed_hit_time_range(5000.0 * kNs);
    check(range.lo == (5000.0 - kStrawHitTimeSelectionNs) * kNs,
          "the range starts one time selection before the seed");
    check(range.hi == (5000.0 + kStrawMaxFlightNs + kStrawHitTimeSelectionNs) * kNs,
          "the range ends the maximum flight time plus one time selection after the seed");
    check(range.contains(range.lo) && range.contains(range.hi), "both ends are in the range");
    check(!range.contains(range.lo - kNs) && !range.contains(range.hi + kNs),
          "times beyond the ends are not");
}

void test_which_candidates_are_refitted(Checker& check) {
    std::vector<Measurement> const meas{hit(100., 1), hit(110., 2), hit(120., 3),
                                        hit(130., 4), hit(140., 5), hit(900., 6)};
    HitTimeRange const allowed{.lo = 100.0 * kNs, .hi = 140.0 * kNs};

    check(kMinHitsPerTrack == 4, "the test assumes four hits make a track");
    check(check_candidate_hits(std::vector<Index>{0, 1, 2, 3}, meas, allowed).has_value(),
          "four hits in the range are refitted");
    check(check_candidate_hits(std::vector<Index>{0, 1, 2, 3, 4}, meas, allowed).has_value(),
          "hits at both ends of the range are allowed");

    auto const few = check_candidate_hits(std::vector<Index>{0, 1, 2}, meas, allowed);
    check(!few && few.error() == CandidateRejection::too_few_hits, "three hits are too few");
    auto const none = check_candidate_hits({}, meas, allowed);
    check(!none && none.error() == CandidateRejection::too_few_hits, "no hits are too few");

    auto const late = check_candidate_hits(std::vector<Index>{0, 1, 2, 5}, meas, allowed);
    check(!late && late.error() == CandidateRejection::hit_outside_time_range,
          "a hit after the range rejects the candidate");
    HitTimeRange const later{.lo = 105.0 * kNs, .hi = 1000.0 * kNs};
    auto const early = check_candidate_hits(std::vector<Index>{0, 1, 2, 3}, meas, later);
    check(!early && early.error() == CandidateRejection::hit_outside_time_range,
          "a hit before the range rejects the candidate");
    // Too few hits is reported first: such a candidate is never looked at further.
    auto const both = check_candidate_hits(std::vector<Index>{0, 5}, meas, allowed);
    check(!both && both.error() == CandidateRejection::too_few_hits,
          "too few hits is reported before a hit outside the range");
}

void test_a_candidate_carries_its_sorted_hit_ids_and_earliest_time(Checker& check) {
    std::vector<Measurement> const meas{hit(130., 40), hit(110., 7), hit(120., 99), hit(140., 3)};
    std::vector<Index> const hits{0, 1, 2, 3};

    auto const candidate = make_track_candidate(goodFit(), hits, meas);
    check(candidate.hitIds == std::vector<std::uint64_t>{3, 7, 40, 99}, "the hit ids are sorted");
    check(candidate.ownTime == 110.0, "the candidate is owned by its earliest hit time, in ns");
    check(candidate.fit.fit_status == 0 && candidate.fit.chi2 == 3.0,
          "a finite fit is passed on unchanged");
}

void test_a_non_finite_fit_is_a_failed_fit(Checker& check) {
    std::vector<Measurement> const meas{hit(100., 1), hit(110., 2), hit(120., 3), hit(130., 4)};
    std::vector<Index> const hits{0, 1, 2, 3};
    double const nan = std::numeric_limits<double>::quiet_NaN();
    double const inf = std::numeric_limits<double>::infinity();

    auto const broken = [&](auto const& spoil) {
        auto fit = goodFit();
        spoil(fit);
        return make_track_candidate(fit, hits, meas).fit.fit_status;
    };
    check(broken([&](auto& f) { f.chi2 = nan; }) == 1, "a NaN chi2 fails the fit");
    check(broken([&](auto& f) { f.q_over_p = inf; }) == 1, "an infinite q/p fails the fit");
    check(broken([&](auto& f) { f.phi = nan; }) == 1, "a NaN phi fails the fit");
    check(broken([&](auto& f) { f.theta = nan; }) == 1, "a NaN theta fails the fit");
    check(broken([&](auto& f) { f.time = -inf; }) == 1, "an infinite time fails the fit");

    auto failed = goodFit();
    failed.fit_status = 1;
    auto const candidate = make_track_candidate(failed, hits, meas);
    check(candidate.fit.fit_status == 1, "a failed fit stays failed");
    check(candidate.hitIds.size() == 4 && candidate.ownTime == 100.0,
          "a failed fit still carries its hits");
}

}  // namespace

int main() {
    Checker check;
    test_the_seed_time_range(check);
    test_which_candidates_are_refitted(check);
    test_a_candidate_carries_its_sorted_hit_ids_and_earliest_time(check);
    test_a_non_finite_fit_is_a_failed_fit(check);
    if (check.failures != 0) {
        std::println(stderr, "{} check(s) failed", check.failures);
        return 1;
    }
    std::puts("track_candidates: all checks passed");
    return 0;
}
