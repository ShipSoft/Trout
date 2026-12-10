// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "detectors/spectrometer/HitUncertainty.hpp"

#include <Acts/Definitions/Units.hpp>

namespace SHiP::trout {

Acts::SquareMatrix2 hitCovariance(HitUncertaintyContext const& /*context*/) {
    // Placeholder, uncalibrated: sigma=100mm was arrived at empirically —
    // widened from an initial sigma=sqrt(10)~3.16mm guess after refit
    // chi2/ndf on real 4-hit tracks stayed ~930 even once the seed's own
    // prior covariance (SpectrometerCkf.hpp's makeSeedFromHitPair) was
    // widened by ~5.5x, which showed this per-hit covariance — not the
    // seed's — was what dominated chi2 once real Kalman updates had pulled
    // the fit onto the real hits. Not a real detector resolution; ignores
    // `context` entirely for now.
    Acts::SquareMatrix2 cov = Acts::SquareMatrix2::Zero();
    double const sigma = 100.0 * Acts::UnitConstants::mm;
    cov(0, 0) = sigma * sigma;
    cov(1, 1) = sigma * sigma;
    return cov;
}

double hitTimeVariance(HitUncertaintyContext const& /*context*/) {
    // Placeholder, uncalibrated: sigma = 1 us. shannon doesn't smear straw
    // hit times yet (they're Geant4 times plus the spill offset), so there's
    // no detector resolution to take this from; it's kept loose, well inside
    // the 2000 ns hit time selection, until the digitisation models it.
    double const sigma = 1000.0 * Acts::UnitConstants::ns;
    return sigma * sigma;
}

}  // namespace SHiP::trout
