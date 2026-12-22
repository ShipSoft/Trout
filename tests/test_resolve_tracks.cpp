// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// Unit test for resolve_tracks(): every track must be decided the same way
// whichever window decides it, so that across neighbouring windows each track
// is written exactly once or (if out-ranked by a clashing candidate) not at
// all. Windows see different candidate sets near their seed-range edges; the
// first cases below build those sets by hand. The last checks resolve_tracks()
// (which finds clashes through a hit index) against the plain n^2 comparison
// on random candidate sets.

#include "detectors/spectrometer/TrackCandidate.hpp"
#include "detectors/spectrometer/resolve_tracks.hpp"
#include "io/TimeWindow.hpp"

#include <SHiP/TrackFitResult.hpp>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <iterator>
#include <limits>
#include <random>
#include <set>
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
    for (auto const& out : outputs) {
        for (auto const& t : out) {
            n += t.q_over_p == tag ? 1 : 0;
        }
    }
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

// A candidate with no hits is not a track: never written, alone or copied.
void hitless() {
    auto const e = candidate(1.0, 500.0, {});
    auto const w1 = resolve_tracks({e, e}, kW1, kMaxSharedHits);
    check(written({w1}, 1.0) == 0, "hitless: a candidate with no hits is not written");
}

// A failed fit is never written, alone or as a copy, and doesn't stop a
// successful fit that shares its hits from being written.
void failed_fits() {
    auto failed = candidate(1.0, 500.0, {1, 2, 3, 4});
    failed.fit.fit_status = 1;
    auto const w1 = resolve_tracks({failed, failed}, kW1, kMaxSharedHits);
    check(written({w1}, 1.0) == 0, "failed: a failed fit is not written");

    // Fewer hits, so the failure would rank first if status weren't the
    // first key.
    auto const good = candidate(2.0, 600.0, {1, 2, 3});
    auto const both = resolve_tracks({failed, good}, kW1, kMaxSharedHits);
    check(written({both}, 1.0) == 0, "failed: not written beside a success");
    check(written({both}, 2.0) == 1, "failed: the success sharing its hits is written");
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

// The rule resolve_tracks() implements, done the obvious way: compare each
// owned candidate with every better-ranked one. Returns the kept tracks' tags
// (q_over_p) in rank order, as resolve_tracks() returns them.
std::vector<double> reference(std::vector<TrackCandidate> const& candidates,
                              TimeWindow const& window, std::size_t maxSharedHits) {
    auto const order = SHiP::trout::detail::rank_candidates(candidates);
    std::vector<double> tags;
    for (auto k = order.begin(); k != order.end(); ++k) {
        auto const& c = candidates[*k];
        if (c.fit.fit_status != 0 || !window.owns(c.ownTime)) {
            continue;
        }
        bool const outranked = std::any_of(order.begin(), k, [&](std::size_t const j) {
            auto const& b = candidates[j];
            std::vector<std::uint64_t> shared;
            std::ranges::set_intersection(b.hitIds, c.hitIds, std::back_inserter(shared));
            return b.hitIds == c.hitIds || shared.size() > maxSharedHits;
        });
        if (!outranked) {
            tags.push_back(c.fit.q_over_p);
        }
    }
    return tags;
}

// The final tie-breaks (q_over_p, phi, theta) with NaNs. Compared with <, a
// NaN is neither less nor greater, so the comparison falls through to the
// next field and the order can be cyclic: a = (NaN, 1), b = (1, 2),
// c = (2, 0) gives a < b < c < a. Then the sort is undefined and the ranking
// depends on the input order, i.e. on the window. The ranking must be the
// same for every input order. Candidates are tagged by ownTime, since
// q_over_p may be NaN here.
std::vector<double> ranked_tags(std::vector<TrackCandidate> const& candidates) {
    std::vector<double> tags;
    for (auto const i : SHiP::trout::detail::rank_candidates(candidates)) {
        tags.push_back(candidates[i].ownTime);
    }
    return tags;
}

void check_order_independent(std::vector<TrackCandidate> const& candidates,
                             std::string const& what) {
    std::vector<std::size_t> perm(candidates.size());
    for (std::size_t i = 0; i < perm.size(); ++i) {
        perm[i] = i;
    }
    std::vector<double> first;
    do {
        std::vector<TrackCandidate> shuffled;
        for (auto const i : perm) {
            shuffled.push_back(candidates[i]);
        }
        auto const tags = ranked_tags(shuffled);
        if (first.empty()) {
            first = tags;
        } else if (tags != first) {
            check(false, what + ": the ranking depends on the input order");
            return;
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
}

void nan_tie_breaks() {
    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
    // Equal up to the parameter tie-breaks: same status, hits and chi2.
    auto const tied = [](double tag, double qOverP, double phi, double theta) {
        auto c = candidate(0.0, tag, {1, 2, 3, 4});
        c.fit.q_over_p = qOverP;
        c.fit.phi = phi;
        c.fit.theta = theta;
        return c;
    };
    check_order_independent(
        {tied(1.0, kNaN, 1.0, 0.0), tied(2.0, 1.0, 2.0, 0.0), tied(3.0, 2.0, 0.0, 0.0)},
        "nan: the q_over_p/phi cycle");
    check_order_independent({tied(1.0, kNaN, 1.0, 0.0), tied(2.0, 1.0, 2.0, 0.0),
                             tied(3.0, 2.0, 0.0, 0.0), tied(4.0, kNaN, 0.5, 0.0)},
                            "nan: two NaN q_over_p");
    check_order_independent(
        {tied(1.0, 0.0, kNaN, 1.0), tied(2.0, 0.0, 1.0, 2.0), tied(3.0, 0.0, 2.0, 0.0)},
        "nan: NaN phi");
    // Two candidates with the same NaN are equal, and the sort isn't stable,
    // so they may come in either order (harmless: exact copies). The sign
    // makes them two NaNs the total order still tells apart.
    check_order_independent({tied(1.0, 0.0, 0.0, kNaN), tied(2.0, 0.0, 0.0, 1.0),
                             tied(3.0, 0.0, 0.0, 2.0), tied(4.0, 0.0, 0.0, -kNaN)},
                            "nan: NaN theta");
    check_order_independent({tied(1.0, kNaN, kNaN, kNaN), tied(2.0, kNaN, 1.0, 0.0),
                             tied(3.0, 1.0, kNaN, 2.0), tied(4.0, 2.0, 0.0, kNaN)},
                            "nan: NaN in several fields");
}

// Random candidate sets with heavy hit sharing (a small hit pool), exact
// copies, failed fits, chi2 ties and a range of maxSharedHits, so every
// branch of the clash rule is exercised.
void random_equivalence() {
    std::mt19937 rng{20261215};  // fixed: reproducible failures
    std::uniform_int_distribution<std::size_t> nCandidates{0, 40};
    std::uniform_int_distribution<std::size_t> nHits{1, 6};
    std::uniform_int_distribution<std::uint64_t> hitPool{0, 30};
    std::uniform_int_distribution<int> chi2Level{0, 3};  // few values, so ties happen
    std::uniform_real_distribution<double> time{-1000.0, 5000.0};
    std::bernoulli_distribution failedFit{0.1};
    std::bernoulli_distribution exactCopy{0.15};
    std::array<std::size_t, 6> const maxShared{0, 1, 2, 3, 4, 6};

    constexpr int kTrials = 2000;
    for (int trial = 0; trial < kTrials; ++trial) {
        std::vector<TrackCandidate> candidates;
        auto const n = nCandidates(rng);
        for (std::size_t i = 0; i < n; ++i) {
            TrackCandidate c;
            if (!candidates.empty() && exactCopy(rng)) {
                // Same hits (and time) as an earlier candidate, new fit.
                auto const& src = candidates[std::uniform_int_distribution<std::size_t>{
                    0, candidates.size() - 1}(rng)];
                c.hitIds = src.hitIds;
                c.ownTime = src.ownTime;
            } else {
                std::set<std::uint64_t> hits;
                for (auto const k = nHits(rng); hits.size() < k;) {
                    hits.insert(hitPool(rng));
                }
                c.hitIds.assign(hits.begin(), hits.end());
                c.ownTime = time(rng);
            }
            c.fit.fit_status = failedFit(rng) ? 1 : 0;
            c.fit.chi2 = chi2Level(rng);
            c.fit.ndf = 1;
            c.fit.q_over_p = static_cast<double>(i);  // unique tag
            candidates.push_back(std::move(c));
        }
        for (auto const& window : {kW1, kW2}) {
            for (auto const m : maxShared) {
                std::vector<double> got;
                for (auto const& t : resolve_tracks(candidates, window, m)) {
                    got.push_back(t.q_over_p);
                }
                check(got == reference(candidates, window, m),
                      "random: trial " + std::to_string(trial) + ", window " +
                          std::to_string(window.index) + ", maxSharedHits " + std::to_string(m) +
                          " differs from the n^2 reference");
            }
        }
    }
}

}  // namespace

int main() {
    chain_across_boundary();
    pair_across_boundary();
    exact_copies();
    hitless();
    failed_fits();
    no_clash();
    nan_tie_breaks();
    random_equivalence();
    if (failures == 0) {
        std::printf("test_resolve_tracks: all checks passed\n");
    }
    return failures == 0 ? 0 : 1;
}
