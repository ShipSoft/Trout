// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// TimeWindow.hpp — the time windows reconstruction runs over.
//
// SHiP has no discrete events, so read_digitised_hits cuts the continuous hit
// stream into time windows, one per data cell of the "window" layer. Each
// window *owns* a slice [own_lo, own_hi) of the time axis: a step of width S
// holding detector hits, plus any empty steps after it. The owned slices tile
// the time axis (the first one extends to -inf, the last one to +inf), so
// anything assigned by "which window owns its time" lands in exactly one
// window.
//
// Each detector then sees its own padded range around the owned slice,
// [own_lo - before, own_hi + after), sized to the time context that
// detector's reconstruction needs (see TimePadding, and the per-detector
// values in DigitisedTimeScan.hpp). Detectors that need no context use zero
// padding and get exactly the owned slice. Anything whose pieces span less
// than `after` past its owned time is fully contained in the owning window's
// padded range.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <optional>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace SHiP::trout {

// How much time context [ns] a detector needs around a window's owned slice.
struct TimePadding {
    double before_ns{0.0};
    double after_ns{0.0};
};

// A half-open time range [lo, hi) [ns].
struct TimeRange {
    double lo{0};
    double hi{0};

    bool contains(double t) const { return t >= lo && t < hi; }
};

struct TimeWindow {
    std::size_t index{0};
    double own_lo{0};  ///< Start of the owned slice [ns], inclusive
    double own_hi{0};  ///< End of the owned slice [ns], exclusive

    bool owns(double t) const { return t >= own_lo && t < own_hi; }

    // The owned slice widened by `padding`.
    TimeRange padded(TimePadding const& padding) const {
        return TimeRange{.lo = own_lo - padding.before_ns, .hi = own_hi + padding.after_ns};
    }
};

// The slices of the time axis that hold at least one of the added times, on a
// fixed grid: slice k is [k * step, (k + 1) * step).
class TimeSlices {
   public:
    explicit TimeSlices(double step) : step_{step} {
        // Negated so that NaN is rejected too.
        if (!(step_ > 0.0) || !std::isfinite(step_)) {
            throw std::invalid_argument("time windows need a finite step_ns > 0");
        }
    }

    void add(double t) {
        if (last_ && t >= edge(*last_) && t < edge(*last_ + 1)) {
            return;  // most hits are in the same slice as the one before
        }
        last_ = slice_of(t);
        occupied_.insert(*last_);
    }

    double step() const { return step_; }
    double edge(std::int64_t k) const { return static_cast<double>(k) * step_; }

    std::vector<std::int64_t> sorted() const {
        std::vector<std::int64_t> slices(occupied_.begin(), occupied_.end());
        std::ranges::sort(slices);
        return slices;
    }

   private:
    std::int64_t slice_of(double t) const {
        // Below this, slice numbers are exact as doubles and neighbouring
        // edges differ. Negated so that non-finite times are rejected too.
        constexpr double kMaxSlice = 4503599627370496.0;  // 2^52
        double const k = std::floor(t / step_);
        if (!(std::abs(k) < kMaxSlice)) {
            throw std::invalid_argument(std::format(
                "time windows: cannot place a hit at {} ns in slices of {} ns; check the hit "
                "times and step_ns",
                t, step_));
        }
        // The division can round across an edge. The edges decide, since
        // windows are compared against those.
        auto const slice = static_cast<std::int64_t>(k);
        if (t < edge(slice)) {
            return slice - 1;
        }
        if (t >= edge(slice + 1)) {
            return slice + 1;
        }
        return slice;
    }

    double step_;
    std::optional<std::int64_t> last_;
    std::unordered_set<std::int64_t> occupied_;
};

// The windows reconstruction runs over: one per occupied slice, in time
// order. Stretches without hits get no window of their own, however long,
// because late decays can leave hits hours after the rest. Each window owns
// everything up to the start of the next one, so the owned slices still tile
// the time axis. That stretch holds none of the added times, only truth.
class TimeWindowing {
   public:
    // Without any occupied slice: one window covering everything.
    explicit TimeWindowing(TimeSlices const& slices) {
        for (auto const k : slices.sorted()) {
            starts_.push_back(slices.edge(k));
        }
        if (starts_.empty()) {
            starts_.push_back(0.0);
        }
    }

    std::size_t size() const { return starts_.size(); }

    // Throws std::out_of_range past the last window. Windows come from
    // read_digitised_hits' driver, which takes the count from this windowing,
    // so that only happens with a driver that doesn't.
    TimeWindow at(std::size_t i) const {
        if (i >= size()) {
            throw std::out_of_range(
                std::format("time window {} requested, but there are only {}; the driver must be "
                            "read_digitised_hits with this source in uses_sources",
                            i, size()));
        }
        double const inf = std::numeric_limits<double>::infinity();
        // Window i's own_hi is bit-for-bit window i + 1's own_lo, so no time
        // falls between owned slices.
        return TimeWindow{.index = i,
                          .own_lo = i == 0 ? -inf : starts_[i],
                          .own_hi = i + 1 == size() ? inf : starts_[i + 1]};
    }

   private:
    std::vector<double> starts_;
};

}  // namespace SHiP::trout
