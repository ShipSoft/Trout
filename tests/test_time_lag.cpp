// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// Unit test for the lag arithmetic the input scan and the streamed reader
// share (io/TimeLag.hpp). The reader is simulated here the way
// read_digitised_hits' WindowedStream reads: in file order, stopping for a
// window once read_past() holds, and rejecting an entry the scan's own test
// would have. For any input the scan would stream, it must never stop before
// an entry that belongs to the window, nor reject an entry.

#include "io/TimeLag.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <random>
#include <string>
#include <vector>

namespace {

using SHiP::trout::read_past;
using SHiP::trout::time_lag;

int failures = 0;

void check(bool ok, std::string const& what) {
    if (!ok) {
        ++failures;
        std::fprintf(stderr, "FAIL: %s\n", what.c_str());
    }
}

constexpr double kInfinity = std::numeric_limits<double>::infinity();

// The scan's max_lag (scan_times, DigitisedTimeScan.hpp).
double scan_lag(std::vector<double> const& times) {
    double latest = -kInfinity;
    double lag = 0.0;
    for (auto const t : times) {
        lag = std::max(lag, time_lag(latest, t));
        latest = std::max(latest, t);
    }
    return lag;
}

// Streams `times` for windows ending at each of `his` (increasing), as
// WindowedStream does. Checks that every entry before each hi has been read
// when it stops and that no entry is rejected.
void stream(std::vector<double> const& times, std::vector<double> const& his, double maxLag,
            std::string const& what) {
    double latest = -kInfinity;
    std::size_t next = 0;
    for (auto const hi : his) {
        while (next < times.size() && !read_past(latest, hi, maxLag)) {
            if (time_lag(latest, times[next]) > maxLag) {
                check(false, what + ": an entry the scan accepted is rejected");
                return;
            }
            latest = std::max(latest, times[next]);
            ++next;
        }
        bool const complete = std::all_of(times.begin() + static_cast<std::ptrdiff_t>(next),
                                          times.end(), [hi](double t) { return t >= hi; });
        if (!complete) {
            check(false, what + ": stopped before an entry of the window");
            return;
        }
    }
}

// The reviewer's case: 1001 then the double just below 1. The exact lag is
// just over 1000 but rounds to 1000, so the scan streams with max_lag 1000.
// Stopping at hi + max_lag = 1001 would miss the second entry, which belongs
// to the window ending at 1.
void rounding_at_the_limit() {
    std::vector<double> const times{1001.0, std::nextafter(1.0, 0.0)};
    check(scan_lag(times) == 1000.0, "limit: the scan's lag rounds to exactly 1000");
    stream(times, {1.0, kInfinity}, 1000.0, "limit");
    // The old stopping rule, for contrast: it stops after the first entry.
    check(!(1001.0 < 1.0 + 1000.0), "limit: hi + max_lag would have stopped at 1001");
}

// The last window (hi = +inf) reads to the end.
void last_window() {
    std::vector<double> const times{5.0, 3.0, 9.0};
    double const lag = scan_lag(times);
    check(!read_past(9.0, kInfinity, lag), "last: never past +inf");
    stream(times, {kInfinity}, lag, "last");
}

// Random roughly time-ordered inputs at large times (where doubles are
// coarse, ~1e-7 ns apart near 1e9 ns), streamed with max_lag set to exactly
// the scan's lag, the tightest the scan still streams. Window ends are placed
// on and next to entry times and entry times plus the lag, where rounding
// decides.
void random_inputs() {
    std::mt19937 rng{20261218};  // fixed: reproducible failures
    std::uniform_real_distribution<double> step{0.0, 50.0};
    std::uniform_real_distribution<double> back{0.0, 300.0};
    std::bernoulli_distribution goesBack{0.2};
    std::uniform_int_distribution<int> nudge{-2, 2};

    constexpr int kTrials = 500;
    for (int trial = 0; trial < kTrials; ++trial) {
        double const base = trial % 2 ? 1e9 : 1e3;
        std::vector<double> times;
        double t = base;
        for (int i = 0; i < 200; ++i) {
            t += step(rng);
            times.push_back(goesBack(rng) ? t - back(rng) : t);
        }
        double const lag = scan_lag(times);

        std::vector<double> his;
        for (auto const x : times) {
            for (double h : {x, x + lag, x - lag}) {
                for (int k = nudge(rng); k != 0; k += k > 0 ? -1 : 1) {
                    h = std::nextafter(h, k > 0 ? kInfinity : -kInfinity);
                }
                his.push_back(h);
            }
        }
        std::ranges::sort(his);
        his.push_back(kInfinity);
        stream(times, his, lag, "random: trial " + std::to_string(trial));
    }
}

}  // namespace

int main() {
    rounding_at_the_limit();
    last_window();
    random_inputs();
    if (failures == 0) {
        std::puts("test_time_lag: all checks passed");
    }
    return failures == 0 ? 0 : 1;
}
