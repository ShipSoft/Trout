// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "detectors/spectrometer/fit_seed.hpp"

#include "detectors/spectrometer/SpectrometerCkf.hpp"
#include "detectors/spectrometer/TrackCandidate.hpp"
#include "detectors/spectrometer/WindowContext.hpp"
#include "detectors/spectrometer/generate_seeds.hpp"
#include "detectors/spectrometer/track_candidates.hpp"

#include <SHiP/TrackFitResult.hpp>
#include <memory>
#include <spdlog/spdlog.h>
#include <utility>
#include <vector>

namespace SHiP::trout {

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

             // The CKF selector is limited to the hit times a candidate of
             // this seed may use (seed_hit_time_range, track_candidates.hpp).
             auto const allowed = seed_hit_time_range(m0.time);
             auto const candidates =
                 ctx->ckf->findCandidateHits(*seed, *ctx->measurements, allowed.lo, allowed.hi);
             for (auto const& hits : candidates) {
                 if (auto const checked = check_candidate_hits(hits, meas, allowed); !checked) {
                     if (checked.error() == CandidateRejection::hit_outside_time_range) {
                         spdlog::warn(
                             "fit_seed: dropped a candidate with a hit outside the seed's time "
                             "range, which the CKF selector should have excluded");
                     }
                     continue;
                 }
                 auto fit = ctx->ckf->refit(*seed, *ctx->measurements, hits);
                 bool const fitted = fit.fit_status == 0;
                 auto candidate = make_track_candidate(std::move(fit), hits, meas);
                 if (fitted && candidate.fit.fit_status != 0) {
                     spdlog::debug("fit_seed: a refit with non-finite results marked as failed");
                 }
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
