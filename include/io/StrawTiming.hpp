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
// predicted time (its seed's station-1 time plus the flight time to that
// surface), in either direction, for the CKF to pick it up. The margins and
// padding below are derived from it and from the maximum flight time
// (kStrawMaxFlightNs). It's an acceptance window, not the straw time resolution
// (that is the refit's hitTimeVariance()). 2 µs is provisional: the right
// scale is probably the maximum drift time plus the signal propagation along
// the wire, to be settled. The seed coincidence is a separate, tighter
// workflow parameter (seed_time_cut_ns, spectrometer_tracking.cpp).
inline constexpr double kStrawHitTimeSelectionNs = 2000.0;

// An upper bound F on the predicted flight time from station 1 to the last
// straw surface, i.e. how far the CKF gate's centre can move from the seed's
// station-1 time. Station 1 front (83.57 m) to station 4 back (95.57 m) is
// 12 m; at the seed's forward cut (cos theta >= 0.9) the path is at most
// ~13.3 m, 44 ns at beta = 1. 100 ns is a generous bound: it holds for a
// predicted beta down to ~0.44. Raise it if the tracker grows longer.
inline constexpr double kStrawMaxFlightNs = 100.0;

// How far before / after a window's owned slice station-1 hits are still
// seeded from. Tracks found there aren't kept by this window; they're context
// for resolve_tracks, which keeps a track unless a better-ranked candidate
// shares hits with it. For the owner to decide that exactly as any other
// window would, it must seed every candidate that can clash with a track it
// owns. With HTS = kStrawHitTimeSelectionNs and F = kStrawMaxFlightNs:
//   - a track seeded at s (its station-1 hit time) uses hits in
//     [s - HTS, s + F + HTS]: the CKF gates each hit on the predicted time,
//     s plus the flight time to that surface (0..F, tracks go forward).
//     The prediction follows the running q/p and can run past s + F, so
//     fit_seed limits the CKF's selection to this range (NearestInTimeGate):
//     it holds by construction, and hits outside it, which some windows
//     hold and others don't, never influence which hits a seed picks;
//   - an owned track X has time t_X (its earliest hit) in the owned slice,
//     and t_X >= s_X - HTS;
//   - a clashing candidate Y shares a hit h with X, so
//     t_X <= h <= s_X + F + HTS <= t_X + 2 HTS + F;
//   - Y's seed satisfies h - F - HTS <= s_Y <= h + HTS, so it lies in
//     [t_X - HTS - F, t_X + 3 HTS + F].
// Not free parameters: smaller margins break that guarantee, larger ones only
// add work. HTS (and the bound F) is what to tune; these follow from it.
inline constexpr double kStrawSeedMarginBeforeNs = kStrawHitTimeSelectionNs + kStrawMaxFlightNs;
inline constexpr double kStrawSeedMarginAfterNs =
    (3.0 * kStrawHitTimeSelectionNs) + kStrawMaxFlightNs;

// The seed range as a padding of the owned slice: generate_seeds seeds from
// station-1 hits in window.padded(kStrawSeedPadding).
inline constexpr TimePadding kStrawSeedPadding{.before_ns = kStrawSeedMarginBeforeNs,
                                               .after_ns = kStrawSeedMarginAfterNs};

// The straw hits each window gets around its owned slice: every hit a track
// seeded anywhere in the seed range [own_lo - kStrawSeedMarginBeforeNs,
// own_hi + kStrawSeedMarginAfterNs) can use, i.e. [s - HTS, s + F + HTS] for
// each seed s there, so no track, owned or context, is cut short at the
// window edge.
inline constexpr TimePadding kStrawTubesPadding{
    .before_ns = kStrawSeedMarginBeforeNs + kStrawHitTimeSelectionNs,
    .after_ns = kStrawSeedMarginAfterNs + kStrawMaxFlightNs + kStrawHitTimeSelectionNs};

}  // namespace SHiP::trout
