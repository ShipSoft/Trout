// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// StrawTiming.hpp — the straw-tube time constants, in one place, so the time
// window reader (how many straw hits a window gets) and tracking (which
// hits it may use) can't drift apart. Plain ns, with no ACTS dependency, so
// the io plugins can use it; tracking converts to ACTS units
// (strawHitTimeSelection in detectors/spectrometer/HitUncertainty.hpp).
//
// These are fixed in C++ on purpose, not workflow parameters.

#pragma once

#include "io/TimeWindow.hpp"

namespace SHiP::trout {

// The CKF time gate: how far a straw hit's time may be from the track's
// predicted time (in practice its seed's station-1 time plus flight time), in
// either direction, for the CKF to pick it up. So every hit of a track lies
// within this of its seed's time, which is what the margins and padding below
// are derived from. It's an acceptance window, not the straw time resolution
// (that is the refit's hitTimeVariance()). 2 µs is provisional: the right
// scale is probably the maximum drift time plus the signal propagation along
// the wire, to be settled. The seed coincidence is a separate, tighter
// workflow parameter (seed_time_cut_ns, spectrometer_tracking.cpp).
inline constexpr double kStrawHitTimeSelectionNs = 2000.0;

// How far before / after a window's owned slice station-1 hits are still
// seeded from. Tracks found there aren't kept by this window; they're context
// for resolve_tracks, which keeps a track unless a better-ranked candidate
// shares hits with it. For the owner to decide that exactly as any other
// window would, it must seed every candidate that can clash with a track it
// owns. With HTS = kStrawHitTimeSelectionNs, and time not a measured
// parameter (every hit of a track lies within HTS of its seed's time):
//   - an owned track X has time t_X (its earliest hit) in the owned slice;
//   - a clashing candidate Y shares a hit h with X, and t_X <= h <= t_X + 2 HTS
//     (both lie within HTS of X's seed);
//   - Y's seed lies within HTS of h, so in [t_X - HTS, t_X + 3 HTS].
// Not free parameters: smaller margins break that guarantee, larger ones only
// add work. HTS is what to tune; these follow from it. (The flight time
// between stations, ~ns, is neglected here and in the padding below.)
inline constexpr double kStrawSeedMarginBeforeNs = kStrawHitTimeSelectionNs;
inline constexpr double kStrawSeedMarginAfterNs = 3.0 * kStrawHitTimeSelectionNs;

// The straw hits each window gets around its owned slice: every hit a track
// seeded anywhere in the seed range [own_lo - kStrawSeedMarginBeforeNs,
// own_hi + kStrawSeedMarginAfterNs) can use, so no track, owned or context,
// is cut short at the window edge.
inline constexpr TimePadding kStrawTubesPadding{
    .before_ns = kStrawSeedMarginBeforeNs + kStrawHitTimeSelectionNs,
    .after_ns = kStrawSeedMarginAfterNs + kStrawHitTimeSelectionNs};

}  // namespace SHiP::trout
