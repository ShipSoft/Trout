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

// Minimum cos(angle from the beam/z axis) a station1->station2 pair's
// implied direction must have to be considered a plausible seed. With
// hundreds of hits per station in a busy window, blind time-coincidence
// pairing alone produces massive combinatorial background — diagnostics
// showed "seed" directions up to ~65 degrees off-axis, landing tens of
// meters away from station 3 (which is only ever a few meters across).
// 0.9 (~26 degrees half-angle) is a first-pass guess, not a measured
// acceptance cut — tighten or loosen based on how it affects yield.
constexpr double kMinForwardCosine = 0.9;

// unfold's "Object": built once per window from WindowContext. phlex's
// unfold calls its predicate and unfold function once per *produced* child,
// with no built-in "skip this one", so the constructor finds every seed up
// front (time-coincident, forward-going station-1/station-2 pairs) and the
// unfold just walks that list; its state is the index of the next seed.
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
        // Only seed from station-1 hits near what this window owns: the rest
        // are seeded by the windows owning them (resolve_tracks keeps each
        // track only in its owner), and seeding them here too would just
        // repeat the CKF work in every overlapping window.
        auto const& meas = ctx->measurements->measurements();
        auto const seedRange = ctx->window.padded(kStrawSeedPadding);
        double const seedLo = seedRange.lo * Acts::UnitConstants::ns;
        double const seedHi = seedRange.hi * Acts::UnitConstants::ns;
        std::vector<ActsExamples::Index> hits1;
        for (auto const& sl :
             ActsExamples::selectModule(ctx->measurements->sourceLinks(), station1Id)) {
            double const t = meas[sl.index()].time;
            if (t >= seedLo && t < seedHi) {
                hits1.push_back(sl.index());
            }
        }
        // Station-2 hits as (time, index), sorted by time, so each station-1
        // hit's partners are one range: a seed has |(t2 - t1) - d/c| <= cut,
        // with d the distance between the hits, d >= 0 and (given the forward
        // cut) d/c <= F (kStrawMaxFlightNs), so t2 - t1 lies in
        // [-cut, F + cut]. Searching only that range finds the same seeds as
        // trying every pair.
        std::vector<std::pair<double, ActsExamples::Index>> hits2;
        for (auto const& sl :
             ActsExamples::selectModule(ctx->measurements->sourceLinks(), station2Id)) {
            hits2.emplace_back(meas[sl.index()].time, sl.index());
        }
        std::ranges::sort(hits2);

        double const cut = ctx->seedTimeCut * Acts::UnitConstants::ns;
        double const maxFlight = kStrawMaxFlightNs * Acts::UnitConstants::ns;
        for (auto const i1 : hits1) {
            auto const& m0 = meas[i1];
            for (auto it = std::ranges::lower_bound(hits2, m0.time - cut, {},
                                                    &std::pair<double, ActsExamples::Index>::first);
                 it != hits2.end() && it->first <= m0.time + maxFlight + cut; ++it) {
                auto const& m1 = meas[it->second];
                Acts::Vector3 const delta = m1.global - m0.global;
                // In ACTS units c = 1, so the distance is the flight time at
                // beta = 1 and dt is the measured time difference minus it.
                double const dt = std::abs((m1.time - m0.time) - delta.norm());
                if (dt > cut) {
                    continue;
                }
                if (delta.normalized().z() >= kMinForwardCosine) {
                    seeds_.push_back(SeedHitPair{.idx0 = i1, .idx1 = it->second});
                }
            }
        }

        auto const& w = ctx->window;
        spdlog::debug(
            "generate_seeds: window {} owning [{}, {}) ns: {} measurements, {} station-1 hits in "
            "seed range, {} station-2 hits, {} seeds",
            w.index, w.own_lo, w.own_hi, meas.size(), hits1.size(), hits2.size(), seeds_.size());
    }

    std::size_t initial_value() const { return 0; }
    std::size_t size() const { return seeds_.size(); }
    SeedHitPair const& seedAt(std::size_t k) const { return seeds_[k]; }

   private:
    std::vector<SeedHitPair> seeds_;
};

}  // namespace

void register_generate_seeds(ModuleProxy const& m, phlex::experimental::identifier const& layer,
                             std::string const& seedLayerName) {
    m.unfold<SeedGenObject>(
         "generate_seeds",
         [](SeedGenObject const& obj, std::size_t next) { return next < obj.size(); },
         [](SeedGenObject const& obj, std::size_t current) {
             return std::make_pair(current + 1, obj.seedAt(current));
         },
         seedLayerName, phlex::concurrency::unlimited)
        .input_family(phlex::product_selector{
            .creator = "prepare_measurements", .layer = layer, .suffix = "window_context"})
        .output_product_suffixes("seed_hit_pair");
}

}  // namespace SHiP::trout
