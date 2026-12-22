// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// acts_geometry_provider.cpp — Phlex resource plugin
//
// Builds a minimal ACTS tracking geometry for the straw-tube spectrometer
// from the real SHiP geometry (via SHiP::GeometryService), replacing the
// hardcoded plane z-positions in ToyDetector/keep_tracks.cpp. One
// Acts::PlaneSurface per tracker station (/SHiP/trackers/station_1..4),
// positioned at each station's real global placement. The result is
// registered as the DetectorGeometry resource.
//
// G4LogicalVolumeStore (used elsewhere, e.g. aegir's detector_construction)
// only carries shape/material, not placement — so unlike that pattern, this
// walks the physical-volume tree from the world down, accumulating
// transforms with G4NavigationHistory (Geant4's own, tested composition
// logic) to recover each station's global position.

#include "acts_geometry_provider.hpp"

#include "SHiP/GeometryService/GeometryThread.h"
#include "phlex/configuration.hpp"
#include "phlex/resource.hpp"

#include <G4GeometryManager.hh>
#include <G4LogicalVolume.hh>
#include <G4LogicalVolumeStore.hh>
#include <G4NavigationHistory.hh>
#include <G4PVPlacement.hh>
#include <G4PhysicalVolumeStore.hh>
#include <G4RegionStore.hh>
#include <G4SolidStore.hh>
#include <G4VPhysicalVolume.hh>
#include <G4VSolid.hh>

#include <Acts/Definitions/Units.hpp>
#include <Acts/Geometry/Blueprint.hpp>
#include <Acts/Geometry/BlueprintOptions.hpp>
#include <Acts/Geometry/CuboidVolumeBounds.hpp>
#include <Acts/Geometry/Extent.hpp>
#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/Geometry/GeometryIdentifier.hpp>
#include <Acts/Geometry/NavigationPolicyFactory.hpp>
#include <Acts/Geometry/StaticBlueprintNode.hpp>
#include <Acts/Geometry/TrackingGeometry.hpp>
#include <Acts/Geometry/TrackingVolume.hpp>
#include <Acts/Navigation/TryAllNavigationPolicy.hpp>
#include <Acts/Surfaces/PlaneSurface.hpp>
#include <Acts/Surfaces/RectangleBounds.hpp>
#include <Acts/Utilities/Logger.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdlib>
#include <filesystem>  // NOLINT(build/c++17)
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace {

constexpr int kNumStations = 4;

struct StationPlacement {
    G4ThreeVector origin;       // global position, G4/mm units
    double halfX{0}, halfY{0};  // transverse bounding-box half-extents, mm
};

using PlacementMap = std::map<std::string, std::optional<StationPlacement>>;

// Single depth-first search from `pv` filling in every requested volume in
// `targets` (one traversal for all stations instead of one per station),
// composing the placement transform with G4NavigationHistory (Geant4's own
// transform composition, rather than hand-rolled affine-transform math) so
// any rotated ancestors above the tracker are handled correctly.
void find_stations(G4VPhysicalVolume const* pv, PlacementMap& targets, std::size_t& remaining,
                   G4NavigationHistory& history) {
    if (auto const it = targets.find(pv->GetName()); it != targets.end() && !it->second) {
        auto const origin = history.GetTopTransform().Inverse().TransformPoint(G4ThreeVector());
        G4ThreeVector pMin;
        G4ThreeVector pMax;
        pv->GetLogicalVolume()->GetSolid()->BoundingLimits(pMin, pMax);
        it->second = StationPlacement{.origin = origin,
                                      .halfX = 0.5 * (pMax.x() - pMin.x()),
                                      .halfY = 0.5 * (pMax.y() - pMin.y())};
        --remaining;
        return;  // stations don't nest inside each other
    }
    auto const* lv = pv->GetLogicalVolume();
    for (std::size_t i = 0; i < lv->GetNoDaughters() && remaining > 0; ++i) {
        auto* daughter = lv->GetDaughter(i);
        history.NewLevel(daughter, kNormal, daughter->GetCopyNo());
        find_stations(daughter, targets, remaining, history);
        history.BackLevel();
    }
}

std::shared_ptr<Acts::TrackingGeometry> build_tracking_geometry(G4VPhysicalVolume* world_pv) {
    auto const station_name = [](int i) {
        return "/SHiP/trackers/station_" + std::to_string(i + 1);
    };

    PlacementMap targets;
    for (int i = 0; i < kNumStations; ++i) {
        targets.emplace(station_name(i), std::nullopt);
    }

    G4NavigationHistory history;
    history.SetFirstEntry(world_pv);
    std::size_t remaining = targets.size();
    find_stations(world_pv, targets, remaining, history);

    std::array<StationPlacement, kNumStations> stations;
    for (int i = 0; i < kNumStations; ++i) {
        auto const& found = targets.at(station_name(i));
        if (!found) {
            throw std::runtime_error("acts_geometry_provider: could not find '" + station_name(i) +
                                     "' in geometry");
        }
        stations[i] = *found;
    }

    // Container volume spanning all stations, plus a margin. Sizes are
    // computed in G4 mm and converted to ACTS units in one place below.
    double minZ = stations.front().origin.z();
    double maxZ = stations.front().origin.z();
    double halfX = 0;
    double halfY = 0;
    for (auto const& s : stations) {
        minZ = std::min(minZ, s.origin.z());
        maxZ = std::max(maxZ, s.origin.z());
        halfX = std::max(halfX, s.halfX);
        halfY = std::max(halfY, s.halfY);
    }
    double const margin_mm = 100.;
    double const containerHalfX = (halfX + margin_mm) * Acts::UnitConstants::mm;
    double const containerHalfY = (halfY + margin_mm) * Acts::UnitConstants::mm;
    double const containerHalfZ = ((0.5 * (maxZ - minZ)) + margin_mm) * Acts::UnitConstants::mm;
    double const containerZ = 0.5 * (maxZ + minZ) * Acts::UnitConstants::mm;

    auto const containerBounds =
        std::make_shared<Acts::CuboidVolumeBounds>(containerHalfX, containerHalfY, containerHalfZ);
    Acts::Transform3 containerTrf = Acts::Transform3::Identity();
    containerTrf.translate(Acts::Vector3(0., 0., containerZ));

    auto worldVolume = std::make_unique<Acts::TrackingVolume>(containerTrf, containerBounds,
                                                              "SpectrometerStations");

    for (int i = 0; i < kNumStations; ++i) {
        auto const& s = stations[i];
        Acts::Transform3 trf = Acts::Transform3::Identity();
        trf.translate(Acts::Vector3(s.origin.x() * Acts::UnitConstants::mm,
                                    s.origin.y() * Acts::UnitConstants::mm,
                                    s.origin.z() * Acts::UnitConstants::mm));

        auto const bounds = std::make_shared<Acts::RectangleBounds>(
            s.halfX * Acts::UnitConstants::mm, s.halfY * Acts::UnitConstants::mm);

        auto const surface = Acts::Surface::makeShared<Acts::PlaneSurface>(trf, bounds);
        surface->assignGeometryId(Acts::GeometryIdentifier{}.withVolume(1).withSensitive(i + 1));
        // Independent of the GeometryIdentifier's sensitive() component above:
        // Surface::isSensitive() reads its own m_isSensitive flag (default
        // false), which is what CombinatorialKalmanFilter::filter() checks
        // before ever attempting createTrackStates. Without this, the CKF
        // treats every station as non-sensitive and never calibrates a hit.
        surface->assignIsSensitive(true);

        worldVolume->addSurface(surface);
    }

    // TrackingVolume::addSurface only registers these for enumeration
    // (visitSurfaces/apply — what SpectrometerMeasurements uses to match
    // hits); it doesn't make them navigable. Building via the raw
    // TrackingVolume constructor gives a volume with zero portals, which
    // TrackingGeometry::geometryVersion() classifies as legacy Gen1 — and for
    // Gen1, Acts::Navigator ignores navigation policies entirely and only
    // searches for the next surface via the (nonexistent, since we never
    // built any) Layer/LayerArray system. Going through the Blueprint/Gen3
    // construction path instead gives the volume real portals, so the
    // Navigator actually consults the navigation policy — TryAllNavigationPolicy
    // tries every surface in volume->surfaces() directly, which is exactly the
    // addSurface-populated list above, plus this volume's portals. Passives
    // aren't needed for this model.
    //
    // A track that misses the remaining stations has to leave through a
    // portal: without portals as candidates, or with a world volume that
    // shares this volume's boundary, the navigator reports itself lost
    // instead of reaching the end of the world. The CKF then keeps stepping
    // (it ignores PropagatorPlainOptions::pathLimit, and its own loop
    // protection does nothing in a field-free region), and the growing steps
    // run the position off to infinity. The envelope gives the world volume
    // room around this one, so leaving it ends the propagation.
    Acts::Blueprint::Config blueprintCfg;
    double const envelope = margin_mm * Acts::UnitConstants::mm;
    blueprintCfg.envelope = Acts::ExtentEnvelope{
        {.x = {envelope, envelope}, .y = {envelope, envelope}, .z = {envelope, envelope}}};
    auto root = std::make_unique<Acts::Blueprint>(blueprintCfg);
    root->addStaticVolume(std::move(worldVolume), [](auto& node) {
        Acts::TryAllNavigationPolicy::Config navPolicyCfg;
        navPolicyCfg.portals = true;
        navPolicyCfg.passives = false;
        node.setNavigationPolicyFactory(std::shared_ptr<Acts::NavigationPolicyFactory>(
            Acts::NavigationPolicyFactory{}
                .add<Acts::TryAllNavigationPolicy>(navPolicyCfg)
                .asUniquePtr()));
    });

    Acts::BlueprintOptions const blueprintOptions;
    auto const gctx = Acts::GeometryContext::dangerouslyDefaultConstruct();
    return root->construct(blueprintOptions, gctx);
}

// A db_file that does not exist is looked up by its filename under
// $SHIPGEOMETRY_ROOT/share/geometry, the same convention as aegir's
// geometry_geomodel_provider, and only there: without SHIPGEOMETRY_ROOT it
// is an error, never a same-named file in the working directory.
std::string resolve_db_file(std::string const& db_file) {
    if (std::filesystem::exists(db_file)) {
        return db_file;
    }
    // Read once, while phlex creates its resources and before any module
    // runs; nothing in the job calls setenv.
    // NOLINTNEXTLINE(concurrency-mt-unsafe)
    if (auto const* root = std::getenv("SHIPGEOMETRY_ROOT")) {
        auto const installed = std::filesystem::path(root) / "share" / "geometry" /
                               std::filesystem::path(db_file).filename();
        if (std::filesystem::exists(installed)) {
            return installed.string();
        }
    }
    throw std::runtime_error("acts_geometry_provider: cannot locate geometry DB '" + db_file +
                             "'; set SHIPGEOMETRY_ROOT or provide an existing path");
}

}  // namespace

namespace SHiP::trout {

DetectorGeometry::DetectorGeometry(std::string const& dbFile) {
    auto const path = resolve_db_file(dbFile);
    SHiP::geometry_thread().run([&] {
        geometryService = SHiP::GeometryService::sharedFromFile(path);
        // Throws if the GeoModel->G4 conversion fails.
        auto& worldLV = geometryService->geant4WorldLogical();
        // Registered in (and owned by) the G4PhysicalVolumeStore; reclaimed
        // by the G4StoreCleanup below, never deleted directly.
        auto* worldPV = new G4PVPlacement(nullptr, G4ThreeVector(), &worldLV, worldLV.GetName(),
                                          nullptr, false, 0);
        trackingGeometry = build_tracking_geometry(worldPV);
    });
}

// Mirrors aegir's Geant4Sim destructor (geant4_module.cpp, issue #68): empty
// the geometry stores on the geometry thread before the static store
// destructors run on the main thread at process exit, where the thread-local
// G4 data (initialised only on the geometry thread) was never set up —
// deleting the still-registered volumes there segfaults
// (~G4PVPlacement -> GetRotation -> null per-thread base).
DetectorGeometry::G4StoreCleanup::~G4StoreCleanup() {
    SHiP::geometry_thread().run([] {
        G4GeometryManager::GetInstance()->OpenGeometry();
        G4RegionStore::Clean();
        G4PhysicalVolumeStore::Clean();
        G4LogicalVolumeStore::Clean();
        G4SolidStore::Clean();
    });
}

}  // namespace SHiP::trout

PHLEX_REGISTER_RESOURCES(r, config) {
    r.add_unlimited_resource<SHiP::trout::DetectorGeometry>(config.get<std::string>("db_file"));
}
