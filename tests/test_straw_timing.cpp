// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// Unit test for the straw-tube time constants (io/StrawTiming.hpp): checks the
// guarantee they are derived for, not just the formulas (the static_asserts in
// prepare_measurements.cpp do that). With HTS the CKF time gate and F the
// maximum flight time, a track seeded at s can use hits in
// [s - HTS, s + F + HTS]. Then:
//   - every candidate that can clash with a track a window owns is seeded in
//     that window's seed range (window.padded(kStrawSeedPadding));
//   - every hit of a track seeded in the seed range is in the window's straw
//     range (window.padded(kStrawTubesPadding)).
// A randomized check covers the general case; hand-built extreme cases show
// that the margins without the flight-time term would fail.
//
// All times are whole ns (HTS and F are too), so sums are exact and the
// half-open range checks can't fail from rounding.

#include "io/StrawTiming.hpp"
#include "io/TimeWindow.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <random>
#include <string>

namespace {

using SHiP::trout::kStrawHitTimeSelectionNs;
using SHiP::trout::kStrawMaxFlightNs;
using SHiP::trout::kStrawSeedPadding;
using SHiP::trout::kStrawTubesPadding;
using SHiP::trout::TimePadding;
using SHiP::trout::TimeWindow;

constexpr double kHts = kStrawHitTimeSelectionNs;
constexpr double kF = kStrawMaxFlightNs;

constexpr TimeWindow kWindow{.index = 0, .own_lo = 0.0, .own_hi = 2000.0};

int failures = 0;

void check(bool ok, std::string const& what) {
    if (!ok) {
        ++failures;
        std::fprintf(stderr, "FAIL: %s\n", what.c_str());
    }
}

// Random whole-ns times, biased to the ends of each range, where the bounds
// are tight (the gate edges, zero and maximum flight).
class Gen {
   public:
    double uniform(double lo, double hi) {
        return static_cast<double>(std::uniform_int_distribution<std::int64_t>{
            static_cast<std::int64_t>(lo), static_cast<std::int64_t>(hi)}(rng_));
    }

    double pick(double lo, double hi) {
        switch (std::uniform_int_distribution<int>{0, 3}(rng_)) {
            case 0:
                return lo;
            case 1:
                return hi;
            default:
                return uniform(lo, hi);
        }
    }

    // A hit the CKF can attach to a track seeded at s: flight f in [0, F] to
    // its surface, then anywhere in the gate around the predicted time.
    double hit(double s) { return s + pick(0.0, kF) + pick(-kHts, kHts); }

    std::size_t index(std::size_t n) {
        return std::uniform_int_distribution<std::size_t>{0, n - 1}(rng_);
    }

   private:
    std::mt19937 rng_{20261215};  // fixed: reproducible failures
};

std::string ns(double t) {
    return std::to_string(static_cast<std::int64_t>(t)) + " ns";
}

// X: a track the window owns (earliest hit in the owned slice). Y: a
// candidate sharing one of X's hits, so it can clash with X. Both must be
// seeded in the window's seed range, and all their hits read in.
void clashing_candidates_are_seeded() {
    Gen g;
    auto const seeds = kWindow.padded(kStrawSeedPadding);
    auto const straws = kWindow.padded(kStrawTubesPadding);

    constexpr int kTrials = 200000;
    int owned = 0;
    for (int trial = 0; trial < kTrials && failures < 20; ++trial) {
        // Wide enough to reach every seed whose track can be owned.
        double const sX =
            g.uniform(kWindow.own_lo - kHts - kF - 10.0, kWindow.own_hi + kHts + 10.0);
        std::array<double, 4> x{};
        for (auto& h : x) {
            h = g.hit(sX);
        }
        double const tX = *std::ranges::min_element(x);
        if (!kWindow.owns(tX)) {
            continue;
        }
        ++owned;

        // Y reached the shared hit h too: h = sY + f + d.
        double const h = x[g.index(x.size())];
        double const sY = h - g.pick(0.0, kF) - g.pick(-kHts, kHts);
        std::array<double, 4> const y{h, g.hit(sY), g.hit(sY), g.hit(sY)};

        std::string const where = "trial " + std::to_string(trial) + ": ";
        check(seeds.contains(sX), where + "owned track's seed " + ns(sX) + " not seeded");
        check(seeds.contains(sY), where + "rival's seed " + ns(sY) + " (shared hit " + ns(h) +
                                      ", owned at " + ns(tX) + ") not seeded");
        for (auto const t : x) {
            check(straws.contains(t), where + "owned track's hit " + ns(t) + " not read");
        }
        for (auto const t : y) {
            check(straws.contains(t), where + "rival's hit " + ns(t) + " not read");
        }
    }
    check(owned > kTrials / 10,
          "generator produced too few owned tracks: " + std::to_string(owned));
}

// The tightest cases of the derivation, built by hand. Each is inside the
// current ranges and outside them without the flight-time term (the margins
// and padding before 2026-12-15), so dropping F again fails here.
void extreme_cases() {
    auto const seeds = kWindow.padded(kStrawSeedPadding);
    auto const straws = kWindow.padded(kStrawTubesPadding);
    auto const seedsNoFlight =
        kWindow.padded(TimePadding{.before_ns = kHts, .after_ns = 3.0 * kHts});
    auto const strawsNoFlight =
        kWindow.padded(TimePadding{.before_ns = kStrawSeedPadding.before_ns + kHts,
                                   .after_ns = kStrawSeedPadding.after_ns + kHts});

    // Latest rival: X owned at the slice's last ns, at the early edge of its
    // gate at zero flight, so seeded HTS later; X's other hit at maximum
    // flight and the late gate edge; Y reaching that hit at zero flight from
    // the early gate edge. sY = t_X + 3 HTS + F.
    double const tX = kWindow.own_hi - 1.0;
    double const sX = tX + kHts;
    double const hLate = sX + kF + kHts;
    double const sLate = hLate + kHts;
    check(seeds.contains(sLate), "latest rival " + ns(sLate) + " is seeded");
    check(!seedsNoFlight.contains(sLate),
          "latest rival " + ns(sLate) + " escapes the seed range without F");

    // Earliest rival: X's earliest hit at the slice's first ns, reached by Y
    // at maximum flight and the late gate edge. sY = t_X - HTS - F.
    double const hEarly = kWindow.own_lo;
    double const sEarly = hEarly - kF - kHts;
    check(seeds.contains(sEarly), "earliest rival " + ns(sEarly) + " is seeded");
    check(!seedsNoFlight.contains(sEarly),
          "earliest rival " + ns(sEarly) + " escapes the seed range without F");

    // Furthest hits: a track seeded at either end of the seed range, at the
    // gate edges (and maximum flight on the late side).
    double const lastHit = (seeds.hi - 1.0) + kF + kHts;
    double const firstHit = seeds.lo - kHts;
    check(straws.contains(lastHit), "last reachable hit " + ns(lastHit) + " is read");
    check(straws.contains(firstHit), "first reachable hit " + ns(firstHit) + " is read");
    check(!strawsNoFlight.contains(lastHit),
          "last reachable hit " + ns(lastHit) + " escapes the padding without F");
}

}  // namespace

int main() {
    clashing_candidates_are_seeded();
    extreme_cases();
    if (failures == 0) {
        std::printf("test_straw_timing: all checks passed\n");
    }
    return failures == 0 ? 0 : 1;
}
