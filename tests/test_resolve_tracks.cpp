// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// Unit test for resolve_tracks(): every track must be decided the same way
// whichever window decides it, so that across neighbouring windows each track
// is written exactly once or (if out-ranked by a clashing candidate) not at
// all. Windows see different candidate sets near their seed-range edges; the
// cases below build those sets by hand.

#include "detectors/spectrometer/TrackCandidate.hpp"
#include "detectors/spectrometer/resolve_tracks.hpp"
#include "io/TimeWindow.hpp"

#include <SHiP/TrackFitResult.hpp>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

namespace {

using SHiP::trout::resolve_tracks;
using SHiP::trout::TimeWindow;
using SHiP::trout::TrackCandidate;

constexpr std::size_t kMaxSharedHits = 1;

// Two neighbouring windows owning [0, 2000) and [2000, 4000) ns.
constexpr TimeWindow kW1{.index = 0, .own_lo = 0.0, .own_hi = 2000.0};
constexpr TimeWindow kW2{.index = 1, .own_lo = 2000.0, .own_hi = 4000.0};

int failures = 0;

void check(bool ok, std::string const& what) {
    if (!ok) {
        ++failures;
        std::fprintf(stderr, "FAIL: %s\n", what.c_str());
    }
}

// A successfully fitted candidate. More hits rank better, so the hit count
// sets the ranking; q_over_p tags the track so the output can be identified.
TrackCandidate candidate(double tag, double time, std::vector<std::uint64_t> hitIds) {
    TrackCandidate c;
    c.fit.fit_status = 0;
    c.fit.chi2 = 1.0;
    c.fit.ndf = 1;
    c.fit.q_over_p = tag;
    c.ownTime = time;
    c.fit.n_meas = static_cast<std::int32_t>(hitIds.size());
    c.hitIds = std::move(hitIds);  // already sorted
    return c;
}

// How often the track tagged `tag` is written across the given window outputs.
std::size_t written(std::vector<std::vector<SHiP::TrackFitResult>> const& outputs, double tag) {
    std::size_t n = 0;
    for (auto const& out : outputs)
        for (auto const& t : out)
            n += t.q_over_p == tag ? 1 : 0;
    return n;
}

// C beats B, B beats A, C and A don't clash; A is owned by W1, B and C by W2,
// and W1 doesn't seed C. A greedy pass would drop A in W1 (B accepted there)
// and keep it in W2 (B dropped for C), so A was written nowhere. Now A's fate
// depends only on B, which both windows see: it's dropped in both, by design.
void chain_across_boundary() {
    auto const a = candidate(1.0, 1900.0, {1, 2, 3, 4});
    auto const b = candidate(2.0, 2050.0, {3, 4, 5, 6, 7});
    auto const c = candidate(3.0, 2100.0, {6, 7, 8, 9, 10, 11});

    auto const w1 = resolve_tracks({a, b}, kW1, kMaxSharedHits);
    auto const w2 = resolve_tracks({a, b, c}, kW2, kMaxSharedHits);
    check(written({w1, w2}, 1.0) == 0, "chain: A (out-ranked by B) is not written");
    check(written({w1, w2}, 2.0) == 0, "chain: B (out-ranked by C) is not written");
    check(written({w1, w2}, 3.0) == 1, "chain: C is written exactly once");

    // The decision on A doesn't depend on whether its window also sees C.
    auto const w1WithC = resolve_tracks({a, b, c}, kW1, kMaxSharedHits);
    check(written({w1WithC}, 1.0) == written({w1}, 1.0), "chain: A's fate is independent of C");
}

// Two clashing tracks either side of the boundary, both seen by both windows:
// exactly one is written, by its owner.
void pair_across_boundary() {
    auto const b = candidate(1.0, 1900.0, {1, 2, 3, 4});
    auto const d = candidate(2.0, 2100.0, {2, 3, 4, 5, 6});

    auto const w1 = resolve_tracks({b, d}, kW1, kMaxSharedHits);
    auto const w2 = resolve_tracks({d, b}, kW2, kMaxSharedHits);
    check(written({w1, w2}, 1.0) == 0, "pair: the worse track is not written");
    check(written({w1, w2}, 2.0) == 1, "pair: the better track is written exactly once");
}

// The same track found from two seeds: written once.
void exact_copies() {
    auto const a = candidate(1.0, 500.0, {1, 2, 3, 4});
    auto const w1 = resolve_tracks({a, a}, kW1, kMaxSharedHits);
    check(written({w1}, 1.0) == 1, "copies: an exact copy is written once");
}

// Tracks sharing no more than maxSharedHits hits are all kept, each by its
// owner only.
void no_clash() {
    auto const a = candidate(1.0, 500.0, {1, 2, 3, 4});
    auto const b = candidate(2.0, 1500.0, {4, 5, 6, 7});  // shares one hit with a
    auto const c = candidate(3.0, 2500.0, {8, 9, 10, 11});

    auto const w1 = resolve_tracks({a, b, c}, kW1, kMaxSharedHits);
    auto const w2 = resolve_tracks({a, b, c}, kW2, kMaxSharedHits);
    check(written({w1, w2}, 1.0) == 1, "no clash: a written once");
    check(written({w1, w2}, 2.0) == 1, "no clash: b written once");
    check(written({w1, w2}, 3.0) == 1, "no clash: c written once");
    check(written({w1}, 3.0) == 0, "no clash: W1 doesn't write W2's track");
}

}  // namespace

int main() {
    chain_across_boundary();
    pair_across_boundary();
    exact_copies();
    no_clash();
    if (failures == 0)
        std::printf("test_resolve_tracks: all checks passed\n");
    return failures == 0 ? 0 : 1;
}
