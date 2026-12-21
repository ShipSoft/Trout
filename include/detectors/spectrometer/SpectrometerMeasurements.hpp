// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// SpectrometerMeasurements.hpp — builds the per-surface measurement and
// source-link containers a CombinatorialKalmanFilter needs, from a flat
// vector of RecHit and a real Acts::TrackingGeometry (see
// acts_geometry_provider.cpp). Unlike ToyDetector, every hit is kept — not
// just one per station — since pattern recognition (not this class) is what
// decides which hits belong to which candidate track.

#pragma once

#include "GeometryContainers.hpp"
#include "HitUncertainty.hpp"
#include "Index.hpp"
#include "IndexSourceLink.hpp"

#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Definitions/TrackParametrization.hpp>
#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/SourceLink.hpp>
#include <Acts/Geometry/GeometryContext.hpp>
#include <Acts/Geometry/GeometryIdentifier.hpp>
#include <Acts/Geometry/TrackingGeometry.hpp>
#include <Acts/Surfaces/Surface.hpp>
#include <Acts/Utilities/CalibrationContext.hpp>
#include <Acts/Utilities/Logger.hpp>
#include <Acts/Utilities/Result.hpp>

#include <SHiP/RecHit.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace SHiP::trout {

// What happened to the straw-tube hits of a window, or of a whole job, when
// they were turned into measurements. Summed over the job and reported once,
// so that no hit is left out without being accounted for.
struct MeasurementDiagnostics {
    std::uint64_t hits{0};         // Straw-tube hits looked at.
    std::uint64_t no_station{0};   // Hits with no station surface within the z window.
    std::uint64_t off_surface{0};  // Hits that could not be put on their station's surface.

    bool operator==(MeasurementDiagnostics const&) const = default;

    MeasurementDiagnostics& operator+=(MeasurementDiagnostics const& other) noexcept {
        hits += other.hits;
        no_station += other.no_station;
        off_surface += other.off_surface;
        return *this;
    }

    // Number of hits that are not among the measurements.
    [[nodiscard]] std::uint64_t dropped() const noexcept { return no_station + off_surface; }
};

class SpectrometerMeasurements {
   public:
    struct Measurement {
        // Non-owning; points into the TrackingGeometry that WindowContext
        // keeps alive alongside this container (see WindowContext.hpp).
        const Acts::Surface* surface = nullptr;
        Acts::Vector3 global;  // kept alongside local for seed construction
        Acts::Vector2 local;
        Acts::SquareMatrix2 covariance;
        // ACTS units (hit.time [ns] * Acts::UnitConstants::ns): for the seed
        // coincidence, the CKF time gate, and the refit's time measurement.
        double time;
        double timeVariance;  // ACTS units, see hitTimeVariance()
        // The hit's id across the whole input (its entry in the straw-tube
        // RNTuple), the same in every window it appears in.
        std::uint64_t hitId;
    };

    // zWindowMm: a hit is assigned to the nearest station surface only if
    // within this z distance — the same tolerance selectOneHitPerStation used,
    // now applied per-hit instead of picking a single best hit per station.
    // The same value is reused as the on-surface tolerance for globalToLocal,
    // since both express "how far off the station plane a hit may sit".
    // hitIds[i] is the id of hits[i] (see Measurement::hitId).
    SpectrometerMeasurements(const Acts::TrackingGeometry& geometry,
                             const Acts::GeometryContext& gctx,
                             const std::vector<SHiP::RecHit>& hits,
                             const std::vector<std::uint64_t>& hitIds, double zWindowMm = 510.0) {
        if (hitIds.size() != hits.size()) {
            throw std::invalid_argument("SpectrometerMeasurements: need one id per hit");
        }
        m_diagnostics.hits = hits.size();
        double const zWindow = zWindowMm * Acts::UnitConstants::mm;
        std::vector<std::pair<const Acts::Surface*, double>> stationSurfaces;
        geometry.visitSurfaces(
            [&](const Acts::Surface* s) { stationSurfaces.emplace_back(s, s->center(gctx).z()); });

        for (std::size_t h = 0; h < hits.size(); ++h) {
            auto const& hit = hits[h];
            Acts::Vector3 const global(hit.position[0] * Acts::UnitConstants::mm,
                                       hit.position[1] * Acts::UnitConstants::mm,
                                       hit.position[2] * Acts::UnitConstants::mm);

            const Acts::Surface* best = nullptr;
            double bestDz = std::numeric_limits<double>::max();
            for (auto const& [s, zSurface] : stationSurfaces) {
                double const dz = std::abs(global.z() - zSurface);
                if (dz < zWindow && dz < bestDz) {
                    bestDz = dz;
                    best = s;
                }
            }
            if (!best) {
                ++m_diagnostics.no_station;
                continue;  // no station within window — drop the hit
            }
            auto locRes = best->globalToLocal(gctx, global, Acts::Vector3::UnitZ(), zWindow);
            if (!locRes.ok()) {
                ++m_diagnostics.off_surface;
                continue;
            }
            double const time = hit.time * Acts::UnitConstants::ns;
            HitUncertaintyContext const uncertaintyContext{.globalPosition = global, .time = time};
            auto const cov = hitCovariance(uncertaintyContext);
            auto const timeVariance = hitTimeVariance(uncertaintyContext);
            auto const idx = static_cast<ActsExamples::Index>(m_measurements.size());
            m_measurements.push_back(Measurement{.surface = best,
                                                 .global = global,
                                                 .local = locRes.value(),
                                                 .covariance = cov,
                                                 .time = time,
                                                 .timeVariance = timeVariance,
                                                 .hitId = hitIds[h]});
            m_sourceLinks.emplace(best->geometryId(), idx);
        }
    }

    const std::vector<Measurement>& measurements() const { return m_measurements; }
    // How many of the hits became measurements, and why the others did not.
    const MeasurementDiagnostics& diagnostics() const { return m_diagnostics; }

    const ActsExamples::GeometryIdMultiset<IndexSourceLink>& sourceLinks() const {
        return m_sourceLinks;
    }

    // Delegate: write calibrated measurement (same shape as
    // ToyDetector::calibrator, looked up by IndexSourceLink instead of
    // MySourceLink).
    template <typename trajectory_t>
    void calibrator(const Acts::GeometryContext&, const Acts::CalibrationContext&,
                    const Acts::SourceLink& sl, typename trajectory_t::TrackStateProxy ts) const {
        auto const& indexSourceLink = sl.get<IndexSourceLink>();
        auto const& m = m_measurements[indexSourceLink.index()];
        ts.allocateCalibrated(m.local, m.covariance);
        // The projector defaults to measuring loc0 twice; without this the
        // second coordinate is compared with loc0 and loc1 is never measured.
        ts.setProjectorSubspaceIndices(std::array{Acts::eBoundLoc0, Acts::eBoundLoc1});
        // Without this, states this calibrator services never carry an
        // uncalibrated source link at all — findCandidateHits() (SpectrometerCkf.hpp)
        // needs it to recover which measurement index a CKF-found state
        // corresponds to.
        ts.setUncalibratedSourceLink(Acts::SourceLink{sl});
    }

    // As calibrator(), plus the hit's time as a third measured coordinate, so
    // the fit has a time to fit. Used by the refit only: the CKF keeps
    // calibrator() and selects hits by its +-strawHitTimeSelection gate.
    template <typename trajectory_t>
    void calibratorWithTime(const Acts::GeometryContext&, const Acts::CalibrationContext&,
                            const Acts::SourceLink& sl,
                            typename trajectory_t::TrackStateProxy ts) const {
        auto const& m = m_measurements[sl.get<IndexSourceLink>().index()];
        Acts::Vector3 const value{m.local[0], m.local[1], m.time};
        Acts::SquareMatrix3 cov = Acts::SquareMatrix3::Zero();
        cov.topLeftCorner<2, 2>() = m.covariance;
        cov(2, 2) = m.timeVariance;
        ts.allocateCalibrated(value, cov);
        ts.setProjectorSubspaceIndices(
            std::array{Acts::eBoundLoc0, Acts::eBoundLoc1, Acts::eBoundTime});
        ts.setUncalibratedSourceLink(Acts::SourceLink{sl});
    }

   private:
    std::vector<Measurement> m_measurements;
    ActsExamples::GeometryIdMultiset<IndexSourceLink> m_sourceLinks;
    MeasurementDiagnostics m_diagnostics;
};

// The CKF's measurement selector: on each surface, of the hits within
// strawHitTimeSelection of the predicted time AND within [allowedLo,
// allowedHi], picks the one spatially nearest the prediction (no branching).
//
// The allowed range is the seed's (fit_seed: [s - HTS, s + F + HTS], see
// io/StrawTiming.hpp). The prediction follows the running q/p and can run
// past s + F; without the range a closer hit beyond it could win over an
// allowed one. Whether that hit is in a window's input depends on the
// window's padding, so the same seed could pick different hits in different
// windows; with the range, only hits every window seeding s holds can be
// picked. ACTS units throughout. Connect to the CKF by instance; it must
// outlive findTracks().
struct NearestInTimeGate {
    std::vector<SpectrometerMeasurements::Measurement> const* measurements = nullptr;
    double allowedLo = -std::numeric_limits<double>::infinity();
    double allowedHi = std::numeric_limits<double>::infinity();

    template <typename TrackStateProxy>
    Acts::Result<std::pair<typename std::vector<TrackStateProxy>::iterator,
                           typename std::vector<TrackStateProxy>::iterator>>
    select(std::vector<TrackStateProxy>& candidates, bool& isOutlier,
           const Acts::Logger& /*logger*/) const {
        isOutlier = false;
        auto best = candidates.end();
        double bestDist2 = std::numeric_limits<double>::max();
        for (auto it = candidates.begin(); it != candidates.end(); ++it) {
            auto const pred = it->predicted();
            auto const sl = it->getUncalibratedSourceLink().template get<IndexSourceLink>();
            double const t = (*measurements)[sl.index()].time;
            if (t < allowedLo || t > allowedHi) {
                continue;
            }
            if (std::abs(t - pred[Acts::eBoundTime]) > strawHitTimeSelection) {
                continue;
            }
            auto const meas = it->template calibrated<2>();
            double const dx = pred[Acts::eBoundLoc0] - meas[0];
            double const dy = pred[Acts::eBoundLoc1] - meas[1];
            double const dist2 = (dx * dx) + (dy * dy);
            if (dist2 < bestDist2) {
                bestDist2 = dist2;
                best = it;
            }
        }
        if (best == candidates.end()) {  // nothing allowed in time: no hit on this surface
            return std::pair{candidates.begin(), candidates.begin()};
        }
        std::iter_swap(candidates.begin(), best);
        return std::pair{candidates.begin(), std::next(candidates.begin())};
    }
};

}  // namespace SHiP::trout
