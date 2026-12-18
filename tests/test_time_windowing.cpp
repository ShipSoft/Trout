// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// Unit test for TimeWindowing's input checks (io/TimeWindow.hpp): the window
// count comes from the hit time span, so a non-finite span or one needing
// more than kMaxTimeWindows windows must be rejected before the count is
// cast to size_t (undefined behaviour for inf, or a driver yielding ~1e14
// data cells for a merely huge span).

#include "io/TimeWindow.hpp"

#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

using SHiP::trout::kMaxTimeWindows;
using SHiP::trout::TimeWindowing;

int failures = 0;

void check(bool ok, std::string const& what) {
    if (!ok) {
        ++failures;
        std::fprintf(stderr, "FAIL: %s\n", what.c_str());
    }
}

bool rejects(double t_min, double t_max, double step) {
    try {
        [[maybe_unused]] TimeWindowing const w{t_min, t_max, step};
        return false;
    } catch (std::invalid_argument const&) {
        return true;
    }
}

constexpr double kInfinity = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kStep = 2000.0;

void counts() {
    check(TimeWindowing{0.0, 10000.0, kStep}.size() == 5, "counts: 10000 ns in 2000 ns steps");
    check(TimeWindowing{0.0, 10001.0, kStep}.size() == 6, "counts: a partial last step");
    check(TimeWindowing{5.0, 5.0, kStep}.size() == 1, "counts: an empty span is one window");
}

// at() throws past the last window rather than return garbage edges.
void bounds() {
    TimeWindowing const w{0.0, 10000.0, kStep};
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

void non_finite() {
    check(rejects(0.0, kInfinity, kStep), "non-finite: t_max = +inf");
    check(rejects(-kInfinity, 0.0, kStep), "non-finite: t_min = -inf");
    check(rejects(kNaN, 0.0, kStep), "non-finite: t_min = NaN");
    check(rejects(0.0, kNaN, kStep), "non-finite: t_max = NaN");
    check(rejects(0.0, 1.0, kNaN), "non-finite: step = NaN");
}

void too_many() {
    double const atCap = static_cast<double>(kMaxTimeWindows) * kStep;
    check(!rejects(0.0, atCap, kStep), "too many: exactly kMaxTimeWindows is allowed");
    check(TimeWindowing{0.0, atCap, kStep}.size() == kMaxTimeWindows,
          "too many: exactly kMaxTimeWindows windows");
    check(rejects(0.0, atCap + kStep, kStep), "too many: one more window is rejected");
    check(rejects(0.0, 1e18, kStep), "too many: a huge hit time");
    check(rejects(0.0, 1.0, 1e-12), "too many: a tiny step");
    // t_max - t_min overflows to inf.
    check(rejects(-1e308, 1e308, kStep), "too many: a span that overflows");
}

}  // namespace

int main() {
    counts();
    bounds();
    non_finite();
    too_many();
    if (failures == 0)
        std::puts("test_time_windowing: all checks passed");
    return failures == 0 ? 0 : 1;
}
