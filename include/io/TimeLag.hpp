// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// TimeLag.hpp — the one piece of arithmetic the first pass over the input
// (scan_times, DigitisedTimeScan.hpp) and streamed reading
// (read_digitised_hits.cpp) must share.
//
// The scan streams an RNTuple only if no entry's lag behind the latest time
// before it exceeds max_lag_ns. The streamed reader then relies on that: once
// it has read past a window's end by more than max_lag_ns, no entry still
// unread can belong to the window. Both sides must compute the lag the same
// way: written differently (hi + max_lag on one side, latest - t on the
// other) they round differently at the limit, so the reader could stop one
// entry early, drop a hit, and then reject the next entry the scan accepted.

#pragma once

namespace SHiP::trout {

// How far t [ns] is behind `latest`, the latest time before it.
inline double time_lag(double latest, double t) {
    return latest - t;
}

// Whether a streamed reader whose latest time read is `latest` has read every
// entry earlier than `hi`, given the scan found no lag above `max_lag`.
// Rounding preserves order, so an unread entry t < hi would have
// time_lag(latest, t) >= time_lag(latest, hi) > max_lag, which the scan rules
// out. Strict, so a lag exactly at the limit keeps reading.
inline bool read_past(double latest, double hi, double max_lag) {
    return time_lag(latest, hi) > max_lag;
}

}  // namespace SHiP::trout
