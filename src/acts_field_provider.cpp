// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// acts_field_provider.cpp — Phlex resource plugin
//
// Loads the spectrometer's magnetic field map once, in the SHiP field-map
// format (field_service docs/field_map_format.md), and registers it as the
// DetectorField resource, an Acts::MagneticFieldProvider shared by every
// algorithm that uses it. acts_geometry_provider.cpp does the same for the
// tracking geometry.

#include "acts_field_provider.hpp"

#include "phlex/configuration.hpp"
#include "phlex/resource.hpp"

#include <SHiP/FieldService/ActsFieldAdapter.h>
#include <SHiP/FieldService/FieldMap.h>
#include <SHiP/FieldService/FieldMapIO.h>
#include <SHiP/Units.hpp>
#include <algorithm>
#include <array>
#include <memory>
#include <spdlog/spdlog.h>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace SHiP::trout {

DetectorField::DetectorField(std::string const& file, std::string const& map,
                             SHiP::Vec3<SHiP::Length> const& translation) {
    // Outside the mapped volume the field is genuinely negligible (the map
    // covers the full magnetic region by construction), so lookups there get
    // B = 0 instead of the evaluator's clamped edge value — the stepper's trial
    // steps routinely poke past the map edges. Anomalies (non-finite values,
    // evaluator exceptions) fail the lookup instead, and the first is logged.
    // SHiP::translated rejects a non-finite translation.
    auto const fieldMap = SHiP::readFieldMap(file, map);
    field = std::make_shared<SHiP::ActsFieldAdapter>(
        SHiP::translated(
            SHiP::zeroOutside(SHiP::makeFieldEvaluator(fieldMap), SHiP::extent(fieldMap)),
            translation),
        [](std::string_view what) {
            spdlog::warn("acts_field_provider: {} — failing field lookups", what);
        });
}

}  // namespace SHiP::trout

namespace {

/// The spectrometer's map and placement: from a placement manifest
/// (`placements`, field_service docs/placements_format.md) when given,
/// otherwise from `file`, `map` and `translation`.
SHiP::FieldMapMagnet spectrometerMagnet(phlex::configuration const& config) {
    auto const directories = SHiP::fieldMapDirectoriesFromEnvironment();
    if (auto const placements = config.get_if_present<std::string>("placements")) {
        if (config.get_if_present<std::string>("file") ||
            config.get_if_present<std::string>("map") ||
            config.get_if_present<std::vector<double>>("translation")) {
            throw std::invalid_argument(
                "acts_field_provider: 'placements' cannot be combined with 'file', 'map' or "
                "'translation'");
        }
        // A bare manifest name is looked up in $SHIPFIELD_ROOT/share/field/,
        // where the ship-field-maps package installs placements.json and its
        // maps.
        auto const name = config.get_if_present<std::string>("magnet").value_or("Spectrometer");
        auto manifest =
            SHiP::findFieldMapFile(*placements, directories).and_then(SHiP::readPlacements);
        if (!manifest) {
            throw std::runtime_error("acts_field_provider: " + manifest.error());
        }
        auto& magnets = manifest->magnets;
        auto const it = std::ranges::find(magnets, name, &SHiP::FieldMapMagnet::name);
        if (it == magnets.end()) {
            throw std::invalid_argument("acts_field_provider: " + *placements + " has no magnet '" +
                                        name + "'");
        }
        return std::move(*it);
    }

    // `file` names the map file (bare filenames are looked up in
    // $SHIPFIELD_ROOT/share/field/) and `map` the map inside it.
    auto const file = SHiP::findFieldMapFile(config.get<std::string>("file"), directories);
    if (!file) {
        throw std::runtime_error("acts_field_provider: " + file.error());
    }
    SHiP::FieldMapMagnet magnet;
    magnet.file = file->string();
    magnet.map = config.get<std::string>("map");
    // Maps are stored in their own frame; `translation` (mm) places the
    // map's origin in the global frame. Omitted means the origins coincide.
    if (auto const t = config.get_if_present<std::vector<double>>("translation")) {
        if (t->size() != magnet.translation.size()) {
            throw std::invalid_argument("acts_field_provider: translation needs 3 values (mm)");
        }
        std::ranges::transform(*t, magnet.translation.begin(),
                               [](double v) { return v * SHiP::units::mm; });
    }
    return magnet;
}

}  // namespace

PHLEX_REGISTER_RESOURCES(r, config) {
    auto const magnet = spectrometerMagnet(config);
    r.add_unlimited_resource<SHiP::trout::DetectorField>(magnet.file, magnet.map,
                                                         magnet.translation);
}
