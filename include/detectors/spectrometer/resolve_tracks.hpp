// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#pragma once

#include "PhlexModuleProxy.hpp"
#include "TrackCandidate.hpp"
#include "io/TimeWindow.hpp"
#include "phlex/core/product_selector.hpp"

#include <SHiP/TrackFitResult.hpp>
#include <cstddef>
#include <string>
#include <vector>

namespace SHiP::trout {

// Removes duplicate tracks among one window's candidates and keeps those the
// window owns:
//
//   1. Rank the candidates: successful fits first, then more hits, then lower
//      chi2/ndf (remaining ties broken by hit ids and track parameters, so the
//      result doesn't depend on the order the seeds were processed in).
//      Every candidate has 4 hits today (one per station), so in practice
//      the ranking is by chi2/ndf.
//   2. Keep a candidate unless some better-ranked candidate clashes with it:
//      shares more than maxSharedHits hits with it, or has exactly the same
//      hits. Whether that better candidate is itself kept doesn't matter.
//   3. Of the kept tracks, return those whose time (earliest hit) the window
//      owns.
//
// Failed fits (fit_status != 0) and candidates with no hits are never
// returned. Failures rank after every success, so they can't out-rank a
// successful fit either (fit_seed never produces hitless candidates).
//
// Step 2 is deliberately local, not a greedy pass: a track's fate depends
// only on the candidates that clash with it, not on a chain of clashes
// through them. The owner window seeds every candidate that can clash with a
// track it owns (the seed margins in io/StrawTiming.hpp are derived for
// this), so it decides each track exactly as any window seeing those
// candidates would, and every track is written once or, if out-ranked by a
// clashing candidate, not at all. The price is over-suppression in chains:
// if C beats B and B beats A, A is dropped even though B is too.
std::vector<SHiP::TrackFitResult> resolve_tracks(std::vector<TrackCandidate> const& candidates,
                                                 TimeWindow const& window,
                                                 std::size_t maxSharedHits);

namespace detail {
// The candidates' indices, best-ranked first (step 1 above). Exposed so the
// unit test can check resolve_tracks() against a brute-force reference that
// ranks exactly alike.
std::vector<std::size_t> rank_candidates(std::vector<TrackCandidate> const& candidates);
}  // namespace detail

// collect_tracks (fold, seed layer -> window layer): gathers every seed's
// track_candidates into one vector per time window.
// resolve_tracks (window layer, transform): that vector + the window (the
// reader's `window` product) -> the window's final track_fit_result vector,
// via resolve_tracks() above.
void register_resolve_tracks(ModuleProxy const& m, std::string const& layerName,
                             phlex::experimental::identifier const& seedLayer,
                             std::size_t maxSharedHits);

}  // namespace SHiP::trout
