// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#pragma once

#include "GeometryContainers.hpp"
#include "PhlexModuleProxy.hpp"
#include "WindowContext.hpp"
#include "phlex/core/product_selector.hpp"

#include <string>

namespace SHiP::trout {

// generate_seeds' per-child output, a single seed's identity: two hit
// indices into WindowContext::measurements (one at station 1, one at station
// 2). fit_seed takes it together with the window's WindowContext and rebuilds
// the actual BoundTrackParameters via makeSeedFromHitPair.
struct SeedHitPair {
    ActsExamples::Index idx0{0};
    ActsExamples::Index idx1{0};
};

// generate_seeds (window layer, unfold): pairs each station-1 hit in the seed
// range with the station-2 hits close enough in time (sorted by time, so a
// range search, not every pair), applies a time-coincidence cut
// (seed_time_cut_ns, via WindowContext::seedTimeCut) and a forward-direction
// cut, and spawns one "seed"-layer child data cell per surviving pair. No static
// `total` is declared for the "seed" layer — phlex::unfold sizes it
// dynamically at runtime.
void register_generate_seeds(ModuleProxy const& m, phlex::experimental::identifier const& layer,
                             std::string const& seedLayerName);

}  // namespace SHiP::trout
