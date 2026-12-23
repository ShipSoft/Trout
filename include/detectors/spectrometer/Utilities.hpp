// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#pragma once

#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/VectorMultiTrajectory.hpp>
#include <Acts/EventData/VectorTrackContainer.hpp>
#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/Utilities/UnitVectors.hpp>

#include <SHiP/TrackFitResult.hpp>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace SHiP::trout {

inline TrackFitResult fromActsFitResult(
    const Acts::Result<Acts::TrackContainer<Acts::VectorTrackContainer, Acts::VectorMultiTrajectory,
                                            Acts::ValueHolder>::TrackProxy>& actsResult,
    Acts::TrackContainer<Acts::VectorTrackContainer, Acts::VectorMultiTrajectory,
                         Acts::ValueHolder>& tracks,
    Acts::GeometryContext const& gctx) {
    TrackFitResult result;
    if (!actsResult.ok()) {
        result.fit_status = 1;
        return result;
    }

    auto track = actsResult.value();
    const auto& params = track.parameters();
    auto const& states = tracks.trackStateContainer();

    result.fit_status = 0;
    result.chi2 = track.chi2();
    result.ndf = track.nDoF();
    result.q_over_p = params[Acts::eBoundQOverP];
    result.phi = params[Acts::eBoundPhi];
    result.theta = params[Acts::eBoundTheta];
    // Fitted time at the reference surface (same state as q/p, phi, theta);
    // the per-measurement times are in the *_t vectors below.
    result.time = params[Acts::eBoundTime] / Acts::UnitConstants::ns;

    // ref_loc used to be {loc0, loc1, 0.0} — the LOCAL position on the
    // reference surface with a dead placeholder third component, not a
    // global position at all (so e.g. it never read anywhere near the
    // first station's real z, no matter how good the fit was). Convert to
    // the surface's actual global position instead.
    if (track.hasReferenceSurface()) {
        Acts::Vector3 const direction(std::sin(result.theta) * std::cos(result.phi),
                                      std::sin(result.theta) * std::sin(result.phi),
                                      std::cos(result.theta));
        auto const global = track.referenceSurface().localToGlobal(
            gctx, Acts::Vector2{params[Acts::eBoundLoc0], params[Acts::eBoundLoc1]}, direction);
        result.ref_loc = {global.x(), global.y(), global.z()};
    } else {
        // No reference surface set — fall back to the old (local-position)
        // behaviour rather than reporting a meaningless global position.
        result.ref_loc = {params[Acts::eBoundLoc0], params[Acts::eBoundLoc1], 0.0};
    }

    states.visitBackwards(track.tipIndex(), [&](auto ts) {
        if (!ts.typeFlags().isMeasurement()) {
            return true;
        }
        if (!(ts.hasCalibrated())) {
            return true;
        }
        if (!ts.hasSmoothed()) {
            return true;
        }

        // loc0/loc1 come first whether or not the state also measures time
        // (the refit's calibratorWithTime adds it as a third coordinate).
        auto const meas = ts.effectiveCalibrated();
        auto const smooth = ts.smoothed();

        Acts::Vector2 fitted;
        fitted << smooth[Acts::eBoundLoc0], smooth[Acts::eBoundLoc1];
        double const fittedTime = smooth[Acts::eBoundTime] / Acts::UnitConstants::ns;
        // The measured time is the third coordinate when the state has one
        // (refit's calibratorWithTime); NaN otherwise, so the time vectors
        // stay aligned with the x/y ones.
        double const inputTime = ts.calibratedSize() == 3
                                     ? meas[2] / Acts::UnitConstants::ns
                                     : std::numeric_limits<double>::quiet_NaN();

        Acts::Vector2 const measured{meas[0], meas[1]};
        // The residual stays in the surface's local frame; the positions are
        // stored as global x/y, like ref_loc, so that they can be compared
        // with hits whatever the surface's placement.
        Acts::Vector2 const residual = measured - fitted;
        auto const& surface = ts.referenceSurface();
        Acts::Vector3 const direction =
            Acts::makeDirectionFromPhiTheta(smooth[Acts::eBoundPhi], smooth[Acts::eBoundTheta]);
        Acts::Vector3 const measuredGlobal = surface.localToGlobal(gctx, measured, direction);
        Acts::Vector3 const fittedGlobal = surface.localToGlobal(gctx, fitted, direction);
        result.input_measurements_x.push_back(measuredGlobal.x());
        result.input_measurements_y.push_back(measuredGlobal.y());
        result.input_measurements_t.push_back(inputTime);
        result.fitted_measurements_x.push_back(fittedGlobal.x());
        result.fitted_measurements_y.push_back(fittedGlobal.y());
        result.fitted_measurements_t.push_back(fittedTime);
        result.residuals_x.push_back(residual[0]);
        result.residuals_y.push_back(residual[1]);
        result.residuals_t.push_back(inputTime - fittedTime);
        return true;
    });
    result.n_meas = static_cast<std::int32_t>(result.input_measurements_x.size());

    return result;
}

}  // namespace SHiP::trout
