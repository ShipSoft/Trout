// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "detectors/spectrometer/resolve_tracks.hpp"

#include <tuple>

#include <algorithm>
#include <cmath>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace SHiP::trout {

namespace {

// Infinity rather than NaN for failed fits, so the sort keeps a strict weak
// ordering.
double chi2_per_ndf(SHiP::TrackFitResult const& f) {
    double const r = f.ndf > 0 ? f.chi2 / f.ndf : std::numeric_limits<double>::infinity();
    return std::isnan(r) ? std::numeric_limits<double>::infinity() : r;
}

// Whether a ranks before b (see resolve_tracks.hpp).
bool better(TrackCandidate const& a, TrackCandidate const& b) {
    if (a.fit.fit_status != b.fit.fit_status) {
        return a.fit.fit_status < b.fit.fit_status;  // 0 is success
    }
    // More hits first. Today every candidate has exactly one hit per station
    // (4), so this never decides and the ranking is by chi2/ndf; it matters
    // once the CKF can pick up more than one hit per station.
    if (a.hitIds.size() != b.hitIds.size()) {
        return a.hitIds.size() > b.hitIds.size();
    }
    if (double const ca = chi2_per_ndf(a.fit), cb = chi2_per_ndf(b.fit); ca != cb) {
        return ca < cb;
    }
    // Deterministic tie-breaks, so every window ranks the same candidates alike.
    if (a.hitIds != b.hitIds) {
        return a.hitIds < b.hitIds;
    }
    // std::strong_order is IEEE totalOrder: unlike <, it orders NaN (and -0
    // before +0), so a fit with NaN parameters can't make the order cyclic,
    // which would be undefined behaviour in the sort and could rank the
    // same candidates differently in different windows.
    for (auto const& [x, y] :
         {std::pair{a.fit.q_over_p, b.fit.q_over_p}, std::pair{a.fit.phi, b.fit.phi},
          std::pair{a.fit.theta, b.fit.theta}}) {
        if (auto const c = std::strong_order(x, y); c != 0) {
            return c < 0;
        }
    }
    return false;
}

// One hit of one candidate, tagged with the candidate's rank (its position
// in the ranked order).
struct HitRef {
    std::uint64_t hit;
    std::size_t rank;
};

}  // namespace

namespace detail {

std::vector<std::size_t> rank_candidates(std::vector<TrackCandidate> const& candidates) {
    std::vector<std::size_t> order(candidates.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::sort(
        order, [&](std::size_t a, std::size_t b) { return better(candidates[a], candidates[b]); });
    return order;
}

}  // namespace detail

std::vector<SHiP::TrackFitResult> resolve_tracks(std::vector<TrackCandidate> const& candidates,
                                                 TimeWindow const& window,
                                                 std::size_t maxSharedHits) {
    auto const order = detail::rank_candidates(candidates);

    // Only candidates that share a hit can clash, so instead of comparing
    // each owned candidate with every better-ranked one (n^2), look its
    // rivals up by hit. Every (hit, rank) pair, sorted by hit then rank: a
    // hit's sharers are contiguous, best-ranked first. ~16 B per hit, i.e.
    // ~64 B per 4-hit candidate, freed on return.
    std::vector<HitRef> index;
    for (std::size_t r = 0; r < order.size(); ++r) {
        for (auto const h : candidates[order[r]].hitIds) {
            index.push_back({.hit = h, .rank = r});
        }
    }
    std::ranges::sort(index, [](HitRef const& x, HitRef const& y) {
        return std::tie(x.hit, x.rank) < std::tie(y.hit, y.rank);
    });

    // Compared against every better-ranked candidate, kept or not (see
    // resolve_tracks.hpp). Exact copies rank next to each other, so the later
    // one clashes with the earlier and only one survives. Only owned tracks
    // are decided: the others are written, if at all, by their own window.
    std::vector<SHiP::TrackFitResult> tracks;
    std::vector<std::size_t> rivals;  // reused across candidates
    for (std::size_t r = 0; r < order.size(); ++r) {
        auto const& c = candidates[order[r]];
        // A failed fit isn't a track, so it's never written. Failures rank
        // after every success, so skipping them changes no other outcome.
        // fit_seed drops candidates under kMinHitsPerTrack, so the hitless
        // check never skips anything today; a hitless candidate isn't a
        // track, and the index couldn't see two of them as copies.
        if (c.fit.fit_status != 0 || c.hitIds.empty() || !window.owns(c.ownTime)) {
            continue;
        }
        // One entry per (better-ranked candidate, hit it shares with c);
        // after sorting, each run is one rival and its length the number of
        // hits they share.
        rivals.clear();
        for (auto const h : c.hitIds) {
            for (auto it = std::ranges::lower_bound(index, h, {}, &HitRef::hit);
                 it != index.end() && it->hit == h && it->rank < r; ++it) {
                rivals.push_back(it->rank);
            }
        }
        std::ranges::sort(rivals);
        bool outranked = false;
        for (auto i = rivals.begin(); i != rivals.end() && !outranked;) {
            auto const j = std::upper_bound(i, rivals.end(), *i);
            auto const shared = static_cast<std::size_t>(j - i);
            auto const& b = candidates[order[*i]];
            // Hit ids within a candidate are unique, so b has exactly c's
            // hits iff it shares all of them and has as many.
            outranked = shared > maxSharedHits ||
                        (shared == c.hitIds.size() && b.hitIds.size() == c.hitIds.size());
            i = j;
        }
        if (!outranked) {
            tracks.push_back(c.fit);
        }
    }
    return tracks;
}

void register_resolve_tracks(ModuleProxy const& m, std::string const& layerName,
                             phlex::identifier const& seedLayer, std::size_t maxSharedHits) {
    auto const layer = phlex::identifier{layerName};

    m.fold(
         "collect_tracks",
         [](std::vector<TrackCandidate>& all, std::vector<TrackCandidate> const& fromSeed) {
             all.insert(all.end(), fromSeed.begin(), fromSeed.end());
         },
         phlex::concurrency::serial, layerName)
        .input_family(phlex::product_selector{
            .creator = own_node(m, "fit_seed"), .layer = seedLayer, .suffix = "track_candidates"})
        .output_product_suffixes("track_candidates");

    m.transform(
         "resolve_tracks",
         [maxSharedHits](std::vector<TrackCandidate> const& candidates,
                         TimeWindow const& window) -> std::vector<SHiP::TrackFitResult> {
             return resolve_tracks(candidates, window, maxSharedHits);
         },
         phlex::concurrency::unlimited)
        .input_family(phlex::product_selector{.creator = own_node(m, "collect_tracks"),
                                              .layer = layer,
                                              .suffix = "track_candidates"},
                      // The window straight from the reader. Must match the other
                      // consumers' selector for it (prepare_measurements), or phlex
                      // refuses the implicit provider at startup.
                      phlex::product_selector{
                          .creator = "rntuple_source", .layer = layer, .suffix = "window"})
        .output_product_suffixes("track_fit_result");
}

}  // namespace SHiP::trout
