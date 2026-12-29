// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// Unit test for find_seeds (detectors/spectrometer/seeding.hpp): which
// station-1/station-2 hit pairs become seeds, and in which order. The
// measurements are made by hand, so no tracking geometry is needed.

#include "detectors/spectrometer/seeding.hpp"
#include "io/StrawTiming.hpp"

#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Definitions/Units.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <print>
#include <random>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using SHiP::trout::find_seeds;
using SHiP::trout::kMinForwardCosine;
using SHiP::trout::SeedHitPair;
using SHiP::trout::TimeRange;
using Measurement = SHiP::trout::SpectrometerMeasurements::Measurement;
using ActsExamples::Index;

constexpr double kCutNs = 5.0;
constexpr TimeRange kAnyTime{.lo = -1e12, .hi = 1e12};
// Station 1 at z = 0 and station 2 three metres downstream.
constexpr double kStation2Z = 3000.0;

// Counts failed checks; each test is handed the one main owns.
struct Checker {
    int failures = 0;

    void operator()(bool ok, std::string_view what) {
        if (!ok) {
            ++failures;
            std::println(stderr, "FAIL: {}", what);
        }
    }
};

// A measurement at (x, y, z) [mm] and time [ns]. Seeding reads nothing else.
Measurement hit(double x, double y, double z, double timeNs) {
    Measurement m{};
    m.global = Acts::Vector3(x, y, z) * Acts::UnitConstants::mm;
    m.time = timeNs * Acts::UnitConstants::ns;
    return m;
}

// Time [ns] light needs from `from` to `to`. In ACTS units c = 1.
double flightNs(Measurement const& from, Measurement const& to) {
    return (to.global - from.global).norm() / Acts::UnitConstants::ns;
}

// A station-2 hit at (x, y) that a particle at the speed of light from
// `first` reaches `lateNs` later than it should.
Measurement partner(Measurement const& first, double x, double y, double lateNs) {
    auto second = hit(x, y, kStation2Z, 0.0);
    second.time = first.time + ((flightNs(first, second) + lateNs) * Acts::UnitConstants::ns);
    return second;
}

void test_a_coincident_forward_pair_is_a_seed(Checker& check) {
    std::vector<Measurement> meas{hit(0., 0., 0., 100.)};
    meas.push_back(partner(meas[0], 50., -20., 0.0));
    std::vector<Index> const s1{0};
    std::vector<Index> const s2{1};

    auto const seeds = find_seeds(meas, s1, s2, kAnyTime, kCutNs);
    check(seeds == std::vector{SeedHitPair{.idx0 = 0, .idx1 = 1}}, "one pair gives one seed");
    check(find_seeds(meas, {}, s2, kAnyTime, kCutNs).empty(), "no station-1 hits, no seeds");
    check(find_seeds(meas, s1, {}, kAnyTime, kCutNs).empty(), "no station-2 hits, no seeds");
}

void test_the_time_cut_is_on_the_time_beyond_the_flight(Checker& check) {
    std::vector<Measurement> meas{hit(0., 0., 0., 100.)};
    meas.push_back(partner(meas[0], 0., 0., 4.0));   // 1
    meas.push_back(partner(meas[0], 0., 0., -4.0));  // 2
    meas.push_back(partner(meas[0], 0., 0., 6.0));   // 3
    meas.push_back(partner(meas[0], 0., 0., -6.0));  // 4
    std::vector<Index> const s1{0};
    std::vector<Index> const s2{1, 2, 3, 4};

    auto const seeds = find_seeds(meas, s1, s2, kAnyTime, kCutNs);
    // In the order of the station-2 times.
    check(
        seeds == std::vector{SeedHitPair{.idx0 = 0, .idx1 = 2}, SeedHitPair{.idx0 = 0, .idx1 = 1}},
        "pairs within the cut are seeds, earliest station-2 hit first");
    check(find_seeds(meas, s1, s2, kAnyTime, 7.0).size() == 4, "a wider cut accepts all four");
}

void test_only_forward_pairs_are_seeds(Checker& check) {
    std::vector<Measurement> meas{hit(0., 0., 0., 100.)};
    // cos = 3000 / hypot(1000, 3000) = 0.949 and 3000 / hypot(2000, 3000) = 0.832.
    meas.push_back(partner(meas[0], 1000., 0., 0.0));
    meas.push_back(partner(meas[0], 2000., 0., 0.0));
    std::vector<Index> const s1{0};
    std::vector<Index> const s2{1, 2};

    check(3000.0 / std::hypot(1000.0, 3000.0) > kMinForwardCosine &&
              3000.0 / std::hypot(2000.0, 3000.0) < kMinForwardCosine,
          "the test's angles are on both sides of the cut");
    auto const seeds = find_seeds(meas, s1, s2, kAnyTime, kCutNs);
    check(seeds == std::vector{SeedHitPair{.idx0 = 0, .idx1 = 1}}, "only the forward pair seeds");
}

void test_only_station_1_hits_in_the_seed_range_are_seeded(Checker& check) {
    // Far enough apart in time that each station-1 hit pairs with its own partner only.
    std::vector<Measurement> meas{hit(0., 0., 0., 1000.), hit(0., 0., 0., 1500.),
                                  hit(0., 0., 0., 2000.), hit(0., 0., 0., 500.)};
    std::vector<Index> const s1{0, 1, 2, 3};
    std::vector<Index> s2;
    for (Index i = 0; i < 4; ++i) {
        meas.push_back(partner(meas[i], 0., 0., 0.0));
        s2.push_back(4 + i);
    }

    // [lo, hi): 1000 is in, 2000 is out. The station-2 hits may be later.
    auto const seeds = find_seeds(meas, s1, s2, TimeRange{.lo = 1000.0, .hi = 2000.0}, kCutNs);
    check(
        seeds == std::vector{SeedHitPair{.idx0 = 0, .idx1 = 4}, SeedHitPair{.idx0 = 1, .idx1 = 5}},
        "station-1 hits in [lo, hi) are seeded, in their order");
}

// The seeds a search over every pair finds: each station-1 hit in `range`
// with each station-2 hit that passes the cuts, visiting the station-2 hits
// in the order find_seeds documents (by time, then by index).
std::vector<SeedHitPair> every_pair_seeds(std::vector<Measurement> const& meas,
                                          std::vector<Index> const& s1,
                                          std::vector<Index> const& s2, TimeRange const& range) {
    std::vector<std::pair<double, Index>> s2_sorted;
    s2_sorted.reserve(s2.size());
    for (auto const i2 : s2) {
        s2_sorted.emplace_back(meas[i2].time, i2);
    }
    std::ranges::sort(s2_sorted);

    std::vector<SeedHitPair> expected;
    for (auto const i1 : s1) {
        double const t1 = meas[i1].time / Acts::UnitConstants::ns;
        if (!range.contains(t1)) {
            continue;
        }
        for (auto const& [t2, i2] : s2_sorted) {
            Acts::Vector3 const delta = meas[i2].global - meas[i1].global;
            double const beyond =
                std::abs(((t2 - meas[i1].time) - delta.norm()) / Acts::UnitConstants::ns);
            if (beyond <= kCutNs && delta.normalized().z() >= kMinForwardCosine) {
                expected.push_back(SeedHitPair{.idx0 = i1, .idx1 = i2});
            }
        }
    }
    return expected;
}

// The range search over time-sorted station-2 hits must find exactly the
// pairs a search over every pair finds.
void test_the_range_search_finds_every_pair(Checker& check) {
    // Fixed seed, so a failure reproduces.
    // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
    std::mt19937 rng{12345};
    std::uniform_real_distribution<double> position{-1500.0, 1500.0};
    std::uniform_real_distribution<double> time{0.0, 400.0};
    std::uniform_real_distribution<double> late{-12.0, 12.0};

    std::vector<Measurement> meas;
    std::vector<Index> s1;
    std::vector<Index> s2;
    for (Index i = 0; i < 60; ++i) {
        s1.push_back(static_cast<Index>(meas.size()));
        meas.push_back(hit(position(rng), position(rng), 0., time(rng)));
        s2.push_back(static_cast<Index>(meas.size()));
        // Half of the station-2 hits belong to a station-1 hit, half are random.
        if (i % 2 == 0) {
            meas.push_back(partner(meas.back(), position(rng), position(rng), late(rng)));
        } else {
            meas.push_back(hit(position(rng), position(rng), kStation2Z, time(rng)));
        }
    }
    TimeRange const range{.lo = 50.0, .hi = 350.0};

    auto const expected = every_pair_seeds(meas, s1, s2, range);

    auto const seeds = find_seeds(meas, s1, s2, range, kCutNs);
    check(expected.size() > 10,
          "the random sample has seeds to find (" + std::to_string(expected.size()) + ")");
    check(seeds.size() == expected.size(),
          "the range search finds " + std::to_string(seeds.size()) + " seeds, every pair gives " +
              std::to_string(expected.size()));
    check(seeds == expected, "the range search finds the same pairs as every pair, in order");
    // A partner can't be further than the maximum flight time plus the cut away.
    for (auto const& seed : seeds) {
        double const dt = (meas[seed.idx1].time - meas[seed.idx0].time) / Acts::UnitConstants::ns;
        check(dt >= -kCutNs && dt <= SHiP::trout::kStrawMaxFlightNs + kCutNs,
              "a seed's time difference is in the searched range");
    }
}

}  // namespace

int main() {
    Checker check;
    test_a_coincident_forward_pair_is_a_seed(check);
    test_the_time_cut_is_on_the_time_beyond_the_flight(check);
    test_only_forward_pairs_are_seeds(check);
    test_only_station_1_hits_in_the_seed_range_are_seeded(check);
    test_the_range_search_finds_every_pair(check);
    if (check.failures != 0) {
        std::println(stderr, "{} check(s) failed", check.failures);
        return 1;
    }
    std::puts("seeding: all checks passed");
    return 0;
}
