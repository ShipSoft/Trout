// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "detectors/spectrometer/generate_seeds.hpp"

#include "io/StrawTiming.hpp"

#include <Acts/Definitions/Units.hpp>
#include <Acts/Geometry/GeometryIdentifier.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <spdlog/spdlog.h>
#include <utility>
#include <vector>

namespace SHiP::trout {

namespace {

// unfold's "Object": built once per window from WindowContext. phlex's
// unfold calls its predicate and unfold function once per *produced* child,
// with no built-in "skip this one", so the constructor finds every seed up
// front (find_seeds, seeding.hpp) and the unfold just walks that list; its
// state is the index of the next seed.
class SeedGenObject {
   public:
    explicit SeedGenObject(std::shared_ptr<WindowContext> const& ctx) {
        if (!ctx || !ctx->measurements) {
            return;
        }

        // Station geometry ids assigned in acts_geometry_provider.cpp: volume 1,
        // sensitive = station index (1-based).
        auto const station1Id = Acts::GeometryIdentifier{}.withVolume(1).withSensitive(1);
        auto const station2Id = Acts::GeometryIdentifier{}.withVolume(1).withSensitive(2);
        auto const stationHits = [&ctx](Acts::GeometryIdentifier const& station) {
            std::vector<ActsExamples::Index> hits;
            for (auto const& sl :
                 ActsExamples::selectModule(ctx->measurements->sourceLinks(), station)) {
                hits.push_back(sl.index());
            }
            return hits;
        };
        auto const hits1 = stationHits(station1Id);
        auto const hits2 = stationHits(station2Id);

        auto const& meas = ctx->measurements->measurements();
        seeds_ =
            find_seeds(meas, hits1, hits2, ctx->window.padded(kStrawSeedPadding), ctx->seedTimeCut);

        auto const& w = ctx->window;
        spdlog::debug(
            "generate_seeds: window {} owning [{}, {}) ns: {} measurements, {} station-1 hits, "
            "{} station-2 hits, {} seeds",
            w.index, w.own_lo, w.own_hi, meas.size(), hits1.size(), hits2.size(), seeds_.size());
    }

    std::size_t initial_value() const { return 0; }
    std::size_t size() const { return seeds_.size(); }
    SeedHitPair const& seedAt(std::size_t k) const { return seeds_[k]; }

   private:
    std::vector<SeedHitPair> seeds_;
};

}  // namespace

void register_generate_seeds(ModuleProxy const& m, phlex::identifier const& layer,
                             std::string const& seedLayerName) {
    m.unfold<SeedGenObject>(
         "generate_seeds",
         [](SeedGenObject const& obj, std::size_t next) { return next < obj.size(); },
         [](SeedGenObject const& obj, std::size_t current) {
             return std::make_pair(current + 1, obj.seedAt(current));
         },
         seedLayerName, phlex::concurrency::unlimited)
        .input_family(phlex::product_selector{.creator = own_node(m, "prepare_measurements"),
                                              .layer = layer,
                                              .suffix = "window_context"})
        .output_product_suffixes("seed_hit_pair");
}

}  // namespace SHiP::trout
