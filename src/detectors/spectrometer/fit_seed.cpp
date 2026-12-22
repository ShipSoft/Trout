// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "detectors/spectrometer/fit_seed.hpp"

#include "detectors/spectrometer/SpectrometerCkf.hpp"
#include "detectors/spectrometer/TrackCandidate.hpp"
#include "detectors/spectrometer/WindowContext.hpp"
#include "detectors/spectrometer/generate_seeds.hpp"
#include "io/StrawTiming.hpp"

#include <Acts/Definitions/Units.hpp>

#include <SHiP/TrackFitResult.hpp>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <spdlog/spdlog.h>
#include <utility>
#include <vector>

namespace SHiP::trout {

namespace {

// The spectrometer has 4 stations — demand a candidate use all of them
// before it's worth a refit. Most CKF candidates are landing at only 1-2
// hits (well under this), which is a strong sign the crude straight-line
// seed / nearest-measurement selector (see SpectrometerCkf.hpp) is picking
// up unrelated-track hits rather than that this cut is too strict.
constexpr std::size_t kMinHitsPerTrack = 4;

}  // namespace

void register_fit_seed(ModuleProxy const& m, phlex::experimental::identifier const& layer,
                       phlex::experimental::identifier const& seedLayer) {
    m.transform(
         "fit_seed",
         [](SeedHitPair const& pair,
            std::shared_ptr<WindowContext> const& ctx) -> std::vector<TrackCandidate> {
             std::vector<TrackCandidate> results;
             if (!ctx || !ctx->measurements || !ctx->ckf) {
                 return results;
             }
             auto const& meas = ctx->measurements->measurements();
             auto const& m0 = meas[pair.idx0];
             auto const& m1 = meas[pair.idx1];
             auto seed = makeSeedFromHitPair(m0, m1);
             if (!seed) {
                 return results;
             }
             // The seed margins (io/StrawTiming.hpp) assume a candidate seeded
             // at s uses hits in [s - HTS, s + F + HTS]. The CKF gates on its
             // predicted time, which follows the running q/p and can run past
             // s + F, so the selector itself is limited to this range: a hit
             // outside it can't be picked, nor displace an allowed one, so the
             // seed finds the same candidates in every window that seeds it.
             double const s = m0.time;
             double const hitLo = s - (kStrawHitTimeSelectionNs * Acts::UnitConstants::ns);
             double const hitHi =
                 s + ((kStrawMaxFlightNs + kStrawHitTimeSelectionNs) * Acts::UnitConstants::ns);
             auto const candidates =
                 ctx->ckf->findCandidateHits(*seed, *ctx->measurements, hitLo, hitHi);
             for (auto const& hits : candidates) {
                 if (hits.size() < kMinHitsPerTrack) {
                     continue;
                 }
                 // Consistency check: the selector already enforces the range.
                 if (std::ranges::any_of(hits, [&](auto const idx) {
                         return meas[idx].time < hitLo || meas[idx].time > hitHi;
                     })) {
                     spdlog::warn(
                         "fit_seed: dropped a candidate with a hit outside the seed's time "
                         "range, which the CKF selector should have excluded");
                     continue;
                 }
                 TrackCandidate candidate{.fit = ctx->ckf->refit(*seed, *ctx->measurements, hits),
                                          .hitIds = {}};
                 // ACTS can report a numerically diverged fit as a success;
                 // non-finite values make it a failed fit, which
                 // resolve_tracks ranks last and never writes.
                 if (auto& f = candidate.fit;
                     f.fit_status == 0 &&
                     !(std::isfinite(f.chi2) && std::isfinite(f.q_over_p) && std::isfinite(f.phi) &&
                       std::isfinite(f.theta) && std::isfinite(f.time))) {
                     spdlog::debug("fit_seed: a refit with non-finite results marked as failed");
                     f.fit_status = 1;
                 }
                 // Owned by its earliest hit's time (see TrackCandidate);
                 // the fitted times are in fit.fitted_measurements_t.
                 double earliest = std::numeric_limits<double>::infinity();
                 candidate.hitIds.reserve(hits.size());
                 for (auto const idx : hits) {
                     candidate.hitIds.push_back(meas[idx].hitId);
                     earliest = std::min(earliest, meas[idx].time);
                 }
                 std::ranges::sort(candidate.hitIds);
                 candidate.ownTime = earliest / Acts::UnitConstants::ns;
                 results.push_back(std::move(candidate));
             }
             return results;
         },
         phlex::concurrency::unlimited)
        .input_family(
            phlex::product_selector{
                .creator = "generate_seeds", .layer = seedLayer, .suffix = "seed_hit_pair"},
            phlex::product_selector{
                .creator = "prepare_measurements", .layer = layer, .suffix = "window_context"})
        .output_product_suffixes("track_candidates");
}

}  // namespace SHiP::trout
