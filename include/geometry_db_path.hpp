// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#pragma once

#include <cstdlib>
#include <filesystem>  // NOLINT(build/c++17)
#include <stdexcept>
#include <string>

namespace SHiP::trout {

// A db_file that does not exist is looked up by its filename under
// $SHIPGEOMETRY_ROOT/share/geometry, the same convention as aegir's
// geometry_geomodel_provider, and only there: without SHIPGEOMETRY_ROOT it
// is an error, never a same-named file in the working directory.
// acts_geometry_provider loads the file this returns and rec_output_module
// records it, so the provenance names the database the job used.
inline std::string resolve_geometry_db(std::string const& db_file) {
    if (std::filesystem::exists(db_file)) {
        return db_file;
    }
    // Read while phlex creates its resources and modules, before any of them
    // runs; nothing in the job calls setenv.
    // NOLINTNEXTLINE(concurrency-mt-unsafe)
    if (auto const* root = std::getenv("SHIPGEOMETRY_ROOT")) {
        auto const installed = std::filesystem::path(root) / "share" / "geometry" /
                               std::filesystem::path(db_file).filename();
        if (std::filesystem::exists(installed)) {
            return installed.string();
        }
    }
    throw std::runtime_error("cannot locate geometry DB '" + db_file +
                             "'; set SHIPGEOMETRY_ROOT or provide an existing path");
}

}  // namespace SHiP::trout
