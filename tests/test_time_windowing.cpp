// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// Unit test for the time windows (io/TimeWindow.hpp): only slices with hits
// get one, together they own every time exactly once, and times that fit no
// slice are rejected before the cast to an integer (undefined for inf).

#include "io/TimeWindow.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

using SHiP::trout::TimeSlices;
using SHiP::trout::TimeWindowing;

int failures = 0;

void check(bool ok, std::string const& what) {
    if (!ok) {
        ++failures;
        std::fprintf(stderr, "FAIL: %s\n", what.c_str());
    }
}

TimeWindowing windows(std::initializer_list<double> times, double step) {
    TimeSlices slices{step};
    for (double const t : times) {
        slices.add(t);
    }
    return TimeWindowing{slices};
}

bool rejects(double t, double step) {
    try {
        [[maybe_unused]] auto const w = windows({t}, step);
        return false;
    } catch (std::invalid_argument const&) {
        return true;
    }
}

// How many windows own `t`.
int owners(TimeWindowing const& w, double t) {
    int n = 0;
    for (std::size_t i = 0; i < w.size(); ++i) {
        n += w.at(i).owns(t) ? 1 : 0;
    }
    return n;
}

constexpr double kInfinity = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kStep = 2000.0;

void counts() {
    check(windows({0.0, 2000.0, 4000.0, 9999.0}, kStep).size() == 4, "counts: slice 3 is empty");
    check(windows({9999.0, 1.0, 9000.0, 2.0}, kStep).size() == 2, "counts: times out of order");
    check(windows({-1.0, 1.0}, kStep).size() == 2, "counts: a negative time");
    check(windows({}, kStep).size() == 1, "counts: no hits is one window");
}

// A hit from a late decay (Trout issue #88) adds one window, not billions.
void late_hit() {
    double const late = 113172624384705.6;
    auto const w = windows({18.3, 2500.0, late}, kStep);
    check(w.size() == 3, "late hit: one window more");
    check(w.at(2).owns(late), "late hit: owned by the last window");
    check(w.at(1).owns(2500.0), "late hit: the hit before it keeps its window");
    check(w.at(1).own_hi == w.at(2).own_lo, "late hit: no gap before its window");
}

// Whatever its time, every hit and truth entry must come out exactly once.
void tiling() {
    auto const w = windows({100.0, 7000.0, 1e14}, kStep);
    for (double const t : {-1e15, -1.0, 0.0, 100.0, 1999.9, 2000.0, 5999.9, 6000.0, 7000.0, 8000.0,
                           5e13, 1e14, 1e18}) {
        check(owners(w, t) == 1, "tiling: " + std::to_string(t) + " has one owner");
    }
    check(owners(windows({}, kStep), 42.0) == 1, "tiling: without hits");
}

// Steps that are no exact double: a time on or next to an edge must be in the
// slice its edges say, or its window would not own it.
void rounding() {
    for (double const step : {0.1, 0.3, 1.0 / 3.0, 1999.7}) {
        for (int k = 1; k < 2000; ++k) {
            double const edge = k * step;
            for (double const t : {std::nextafter(edge, 0.0), edge, std::nextafter(edge, 1e9)}) {
                TimeSlices slices{step};
                slices.add(t);
                auto const s = slices.sorted().front();
                check(t >= slices.edge(s) && t < slices.edge(s + 1),
                      "rounding: " + std::to_string(t) + " in steps of " + std::to_string(step));
            }
        }
    }
}

// at() throws past the last window rather than return garbage edges.
void bounds() {
    auto const w = windows({0.0, 10000.0}, kStep);
    bool threw = false;
    try {
        [[maybe_unused]] auto const last = w.at(w.size() - 1);
    } catch (std::out_of_range const&) {
        threw = true;
    }
    check(!threw, "bounds: the last window is in range");
    threw = false;
    try {
        [[maybe_unused]] auto const past = w.at(w.size());
    } catch (std::out_of_range const&) {
        threw = true;
    }
    check(threw, "bounds: one past the last window throws out_of_range");
}

void unusable() {
    check(rejects(kInfinity, kStep), "unusable: t = +inf");
    check(rejects(-kInfinity, kStep), "unusable: t = -inf");
    check(rejects(kNaN, kStep), "unusable: t = NaN");
    check(rejects(1.0, kNaN), "unusable: step = NaN");
    check(rejects(1.0, 0.0), "unusable: step = 0");
    check(rejects(1.0, -1.0), "unusable: step < 0");
    check(rejects(1.0, kInfinity), "unusable: step = inf");
    check(rejects(1e300, kStep), "unusable: a time too large for the grid");
    check(rejects(1.0, 1e-300), "unusable: a step too small for the grid");
}

}  // namespace

int main() {
    counts();
    late_hit();
    tiling();
    rounding();
    bounds();
    unusable();
    if (failures == 0) {
        std::puts("test_time_windowing: all checks passed");
    }
    return failures == 0 ? 0 : 1;
}
