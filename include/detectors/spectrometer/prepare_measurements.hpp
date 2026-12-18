// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#pragma once

#include "PhlexModuleProxy.hpp"
#include "phlex/core/product_selector.hpp"

namespace SHiP::trout {

// prepare_measurements (window layer, transform): straw_tubes_hits (+ their
// ids and the time window) + tracking_geometry -> WindowContext
// (SpectrometerMeasurements + SpectrometerCkf + the window), built ONCE per
// window and shared by every seed spawned
// downstream (rather than rebuilt per seed, which would also reload the
// field file every time). seedTimeCutNs is passed on to generate_seeds
// through the WindowContext; the seed range is not, since generate_seeds
// derives it from the window and io/StrawTiming.hpp itself.
void register_prepare_measurements(ModuleProxy const& m,
                                   phlex::experimental::identifier const& layer,
                                   double seedTimeCutNs);

}  // namespace SHiP::trout
