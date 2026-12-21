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
using SHiP::trout::MeasurementDiagnostics;
using SHiP::trout::seed_hit_time_range;
using SHiP::trout::TrackingDiagnostics;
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

void test_the_diagnostics_account_for_every_candidate(Checker& check) {
    std::vector<Measurement> const meas{hit(100., 1), hit(110., 2), hit(120., 3), hit(130., 4)};
    std::vector<Index> const hits{0, 1, 2, 3};

    TrackingDiagnostics seed{.seeds = 1};
    check(seed.adds_up(), "a seed without candidates adds up");

    // Four CKF candidates: two rejected, one fitted, one diverged.
    seed.ckf_candidates = 4;
    check(!seed.adds_up(), "candidates that are not yet accounted for don't add up");
    seed.record(CandidateRejection::too_few_hits);
    seed.record(CandidateRejection::hit_outside_time_range);
    seed.record(make_track_candidate(goodFit(), hits, meas), true);
    auto diverged = goodFit();
    diverged.chi2 = std::numeric_limits<double>::quiet_NaN();
    seed.record(make_track_candidate(diverged, hits, meas), true);

    check(seed == TrackingDiagnostics{.seeds = 1,
                                      .ckf_candidates = 4,
                                      .too_few_hits = 1,
                                      .hit_outside_time_range = 1,
                                      .failed_fits = 1,
                                      .non_finite_fits = 1,
                                      .fitted_candidates = 1},
          "each candidate is counted under what happened to it");
    check(seed.adds_up(), "rejected, failed and fitted candidates add up to the CKF's");

    // A refit that itself failed is a failed fit, not a non-finite one.
    TrackingDiagnostics other{.seeds = 1, .seeds_without_parameters = 1};
    auto failed = goodFit();
    failed.fit_status = 1;
    ++other.ckf_candidates;
    other.record(make_track_candidate(failed, hits, meas), false);
    check(other.failed_fits == 1 && other.non_finite_fits == 0,
          "a failed refit is not counted as non-finite");

    seed += other;
    check(seed == TrackingDiagnostics{.seeds = 2,
                                      .seeds_without_parameters = 1,
                                      .ckf_candidates = 5,
                                      .too_few_hits = 1,
                                      .hit_outside_time_range = 1,
                                      .failed_fits = 2,
                                      .non_finite_fits = 1,
                                      .fitted_candidates = 1},
          "diagnostics add up field by field");
    check(seed.adds_up(), "and still account for every candidate");
}

void test_the_measurement_diagnostics_add_up(Checker& check) {
    MeasurementDiagnostics total{.hits = 10, .no_station = 1, .off_surface = 2};
    total += MeasurementDiagnostics{.hits = 5, .no_station = 3, .off_surface = 0};
    check(total == MeasurementDiagnostics{.hits = 15, .no_station = 4, .off_surface = 2},
          "measurement diagnostics add up field by field");
    check(total.dropped() == 6, "dropped hits are those without a station or off its surface");
}

}  // namespace

int main() {
    Checker check;
    test_the_seed_time_range(check);
    test_which_candidates_are_refitted(check);
    test_a_candidate_carries_its_sorted_hit_ids_and_earliest_time(check);
    test_a_non_finite_fit_is_a_failed_fit(check);
    test_the_diagnostics_account_for_every_candidate(check);
    test_the_measurement_diagnostics_add_up(check);
    if (check.failures != 0) {
        std::println(stderr, "{} check(s) failed", check.failures);
        return 1;
    }
    std::puts("track_candidates: all checks passed");
    return 0;
}
