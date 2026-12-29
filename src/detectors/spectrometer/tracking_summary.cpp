// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "detectors/spectrometer/tracking_summary.hpp"

#include "detectors/spectrometer/SpectrometerMeasurements.hpp"
#include "detectors/spectrometer/track_candidates.hpp"

#include <spdlog/spdlog.h>

namespace SHiP::trout {

void register_tracking_summary(ModuleProxy const& m, phlex::identifier const& layer,
                               phlex::identifier const& seedLayer) {
    // The folds run serially, so the accumulators need no synchronisation.
    m.fold(
         "measurement_summary",
         [](MeasurementDiagnostics& total, MeasurementDiagnostics const& window) {
             total += window;
         },
         phlex::concurrency::serial, "job")
        .input_family(phlex::product_selector{.creator = own_node(m, "prepare_measurements"),
                                              .layer = layer,
                                              .suffix = "diagnostics"})
        .output_product_suffixes("summary");

    m.observe(
         "report_measurements",
         [](MeasurementDiagnostics const& total) {
             spdlog::info(
                 "spectrometer_tracking: {} of {} straw-tube hits became measurements ({} with no "
                 "station in reach, {} not on their station's surface); a hit is counted once "
                 "per time window that reads it",
                 total.hits - total.dropped(), total.hits, total.no_station, total.off_surface);
         },
         phlex::concurrency::serial)
        .input_family(phlex::product_selector{
            .creator = own_node(m, "measurement_summary"), .layer = "job", .suffix = "summary"});

    m.fold(
         "seed_summary",
         [](TrackingDiagnostics& total, TrackingDiagnostics const& seed) { total += seed; },
         phlex::concurrency::serial, "job")
        .input_family(phlex::product_selector{
            .creator = own_node(m, "fit_seed"), .layer = seedLayer, .suffix = "diagnostics"})
        .output_product_suffixes("summary");

    m.observe(
         "report_seeds",
         [](TrackingDiagnostics const& total) {
             spdlog::info(
                 "spectrometer_tracking: {} seeds ({} without track parameters) gave {} CKF "
                 "candidates: {} with too few hits, {} failed refits ({} of them with non-finite "
                 "results), {} fitted; a seed is counted once per time window that seeds it",
                 total.seeds, total.seeds_without_parameters, total.ckf_candidates,
                 total.too_few_hits, total.failed_fits, total.non_finite_fits,
                 total.fitted_candidates);
             if (total.hit_outside_time_range != 0) {
                 spdlog::warn(
                     "spectrometer_tracking: dropped {} CKF candidates with a hit outside their "
                     "seed's time range, which the CKF selector should have excluded",
                     total.hit_outside_time_range);
             }
         },
         phlex::concurrency::serial)
        .input_family(phlex::product_selector{
            .creator = own_node(m, "seed_summary"), .layer = "job", .suffix = "summary"});
}

}  // namespace SHiP::trout
