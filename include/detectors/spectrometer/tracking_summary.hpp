// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#pragma once

#include "PhlexModuleProxy.hpp"
#include "phlex/core/product_selector.hpp"

namespace SHiP::trout {

// tracking_summary (folds to the job, and job-layer observers): sums the
// diagnostics that prepare_measurements returns per window and fit_seed per
// seed, and logs each total once, after the last window: how many hits became
// measurements, how many seeds and CKF candidates there were, and why the
// others were dropped.
//
// The two totals are logged separately because a job can have windows and no
// seeds, in which case the seed total never arrives.
void register_tracking_summary(ModuleProxy const& m, phlex::experimental::identifier const& layer,
                               phlex::experimental::identifier const& seedLayer);

}  // namespace SHiP::trout
