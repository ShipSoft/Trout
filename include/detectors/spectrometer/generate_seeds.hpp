// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#pragma once

#include "GeometryContainers.hpp"
#include "PhlexModuleProxy.hpp"
#include "WindowContext.hpp"
#include "phlex/core/product_selector.hpp"
#include "seeding.hpp"

#include <string>

namespace SHiP::trout {

// generate_seeds (window layer, unfold): finds the window's seeds with
// find_seeds (seeding.hpp), which pairs each station-1 hit in the seed
// range with the station-2 hits close enough in time (sorted by time, so a
// range search, not every pair), applies a time-coincidence cut
// (seed_time_cut_ns, via WindowContext::seedTimeCut) and a forward-direction
// cut, and spawns one "seed"-layer child data cell per surviving pair. No static
// `total` is declared for the "seed" layer — phlex::unfold sizes it
// dynamically at runtime.
void register_generate_seeds(ModuleProxy const& m, phlex::experimental::identifier const& layer,
                             std::string const& seedLayerName);

}  // namespace SHiP::trout
