// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later
#pragma once

#include <Acts/Geometry/TrackingGeometry.hpp>
#include <Acts/Surfaces/SurfacePlacementBase.hpp>

#include <memory>
#include <string>
#include <vector>

namespace SHiP::trout {

// The tracking geometry, registered as a phlex resource by the
// acts_geometry_provider plugin and handed to algorithms that declare
// phlex::resource<DetectorGeometry>{}. It is built once, before any module
// loads, and destroyed after all of them.
struct DetectorGeometry {
    // Reads the tracker stations published in the GeoModel database `dbFile`
    // and builds the tracking geometry from them. Defined in
    // acts_geometry_provider.cpp.
    explicit DetectorGeometry(std::string const& dbFile);

    DetectorGeometry(DetectorGeometry const&) = delete;
    DetectorGeometry& operator=(DetectorGeometry const&) = delete;
    DetectorGeometry(DetectorGeometry&&) = delete;
    DetectorGeometry& operator=(DetectorGeometry&&) = delete;
    ~DetectorGeometry() = default;

    // Place the sensitive surfaces (one per station). The surfaces point back
    // at them, so they are declared first and outlive the tracking geometry.
    std::vector<std::shared_ptr<const Acts::SurfacePlacementBase>> detectorElements;
    std::shared_ptr<const Acts::TrackingGeometry> trackingGeometry;
};

}  // namespace SHiP::trout
