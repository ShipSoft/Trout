// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "detectors/spectrometer/prepare_measurements.hpp"

#include "acts_field_provider.hpp"
#include "acts_geometry_provider.hpp"
#include "detectors/spectrometer/HitUncertainty.hpp"
#include "detectors/spectrometer/WindowContext.hpp"
#include "io/StrawTiming.hpp"
#include "phlex/core/resource_api.hpp"

#include <tuple>

#include <Acts/Geometry/GeometryContext.hpp>

#include <SHiP/RecHit.hpp>
#include <SHiP/detectors/StrawTubesHit.hpp>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace SHiP::trout {

// A track seeded at s anywhere in the seed range (owned slice widened by the
// seed margins) can use hits in [s - HTS, s + F + HTS] (F: the maximum flight
// time, see io/StrawTiming.hpp), so the straw tubes' padded range must cover
// all of them.
static_assert(kStrawTubesPadding.before_ns >= kStrawSeedMarginBeforeNs + kStrawHitTimeSelectionNs &&
                  kStrawTubesPadding.after_ns >=
                      kStrawSeedMarginAfterNs + kStrawMaxFlightNs + kStrawHitTimeSelectionNs,
              "straw-tube time padding doesn't cover every hit a margin-seeded track can use");

// resolve_tracks decides each owned track from the candidates that clash with
// it, so the owner must seed all of them (derivation in io/StrawTiming.hpp).
static_assert(kStrawSeedMarginBeforeNs >= kStrawHitTimeSelectionNs + kStrawMaxFlightNs &&
                  kStrawSeedMarginAfterNs >= (3.0 * kStrawHitTimeSelectionNs) + kStrawMaxFlightNs,
              "seed margins don't cover every candidate that can clash with an owned track");

void register_prepare_measurements(ModuleProxy const& m,
                                   phlex::experimental::identifier const& layer,
                                   double seedTimeCutNs) {
    m.transform(
         "prepare_measurements",
         [seedTimeCutNs](std::shared_ptr<std::vector<SHiP::StrawTubesHit>> const& ip,
                         std::shared_ptr<std::vector<std::uint64_t>> const& ids,
                         TimeWindow const& window, DetectorGeometry const* detector,
                         DetectorField const* field)
             -> std::tuple<std::shared_ptr<WindowContext>, MeasurementDiagnostics> {
             auto ctx = std::make_shared<WindowContext>();
             ctx->window = window;
             ctx->seedTimeCut = seedTimeCutNs;

             if (!ip || !ids) {
                 return std::tuple{std::move(ctx), MeasurementDiagnostics{}};
             }

             std::vector<SHiP::RecHit> hits;
             hits.reserve(ip->size());
             for (auto const& h : *ip) {
                 hits.push_back(h.rec_hit);
             }

             auto const gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
             ctx->measurements = std::make_shared<SpectrometerMeasurements>(
                 *detector->trackingGeometry, gctx, hits, *ids);
             ctx->ckf = std::make_shared<SpectrometerCkf>(detector->trackingGeometry, field->field);
             auto const diagnostics = ctx->measurements->diagnostics();
             return std::tuple{std::move(ctx), diagnostics};
         },
         phlex::concurrency::unlimited)
        .input_family(
            phlex::product_selector{
                .creator = "rntuple_source", .layer = layer, .suffix = "straw_tubes_hits"},
            phlex::product_selector{
                .creator = "rntuple_source", .layer = layer, .suffix = "straw_tubes_hit_ids"},
            phlex::product_selector{
                .creator = "rntuple_source", .layer = layer, .suffix = "window"},
            phlex::resource<DetectorGeometry>{}, phlex::resource<DetectorField>{})
        // Positional: the elements of the returned tuple.
        .output_product_suffixes("window_context", "diagnostics");
}

}  // namespace SHiP::trout
