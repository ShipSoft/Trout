// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// rec_output_module.cpp — Phlex module plugin
//
// Observers for reconstructed output:
//   - RNTuple parallel writer that stores each reconstructed object collection in
//     its own RNTuple within a single ROOT output file
//   - Validation histograms

#include "HistoFileService.hpp"
#include "PhlexModuleProxy.hpp"
#include "TFile.h"
#include "TH1D.h"
#include "detectors/calorimeter/calorimeter_histogrammer.hpp"
#include "detectors/spectrometer/SpectrometerHistogrammer.hpp"
#include "detectors/surround_tagger/surround_tagger_histogrammer.hpp"
#include "detectors/timing_detector/timing_detector_histogrammer.hpp"
#include "detectors/upstream_tagger/upstream_tagger_histogrammer.hpp"
#include "geometry_db_path.hpp"
#include "io/provenance_on_close.hpp"
#include "io/typed_rntuple_writer.hpp"
#include "phlex/core/product_selector.hpp"
#include "phlex/module.hpp"

#include <ROOT/RHist.hxx>
#include <ROOT/RHistConcurrentFiller.hxx>
#include <ROOT/RHistFillContext.hxx>
#include <ROOT/RNTupleFillContext.hxx>
#include <ROOT/RNTupleFillStatus.hxx>
#include <ROOT/RNTupleModel.hxx>
#include <ROOT/RNTupleParallelWriter.hxx>
#include <tuple>
#include <type_traits>

#include <SHiP/SimHit.hpp>
#include <SHiP/SimParticle.hpp>
#include <SHiP/TrackFitResult.hpp>
#include <SHiP/detectors/CaloHit.hpp>
#include <SHiP/detectors/SBTHit.hpp>
#include <SHiP/detectors/TimeDetHit.hpp>
#include <SHiP/detectors/UBTHit.hpp>
#include <array>
#include <cstdint>
#include <exception>
#include <filesystem>  // NOLINT(build/c++17)
#include <iterator>
#include <map>
#include <memory>
#include <mutex>
#include <oneapi/tbb/enumerable_thread_specific.h>
#include <optional>
#include <spdlog/spdlog.h>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace SHiP::trout {

namespace {

// The RNTuple output plus its provenance record. The record is declared first,
// so it is destroyed after the writer: it is appended once the reconstructed
// objects are committed and the file is closed.
class RecOutputWriter {
   public:
    RecOutputWriter(std::string const& filename, bool isSim, bool simParticles,
                    ProvenanceConfig provenance)
        : provenance_{filename, std::move(provenance)}, writer_{filename, isSim, simParticles} {
        provenance_.arm();
    }

    template <typename Hit>
    void write(std::vector<Hit> const& hits) {
        // Every data cell carries each collection once; the tracks are the
        // one counted.
        if constexpr (std::is_same_v<Hit, SHiP::TrackFitResult>) {
            provenance_.count_cell();
        }
        writer_.write(hits);
    }

    template <typename Hit>
    void write_sim(std::shared_ptr<std::vector<Hit>> const& hits) {
        writer_.write_sim(hits);
    }

   private:
    ProvenanceOnClose provenance_;
    HitRNTupleWriter writer_;
};

using HistD = ROOT::Experimental::RHist<double>;
using FillerD = ROOT::Experimental::RHistConcurrentFiller<double>;
using ContextD = ROOT::Experimental::RHistFillContext<double>;

// Simulation-truth validation: sim_hits/sim_particles multiplicity and
// position distributions. Only ever registered when isSim (see
// PHLEX_REGISTER_ALGORITHMS below). The particle histograms are only written
// out withParticles, so an output without sim_particles has none rather than
// empty ones.
class SimTruthHistogrammer {
   public:
    SimTruthHistogrammer(std::shared_ptr<HistoFileService> file_service, bool withParticles)
        : file_service_{std::move(file_service)},
          with_particles_{withParticles},
          h_hit_multiplicity_{make_hist(1000, -0.5, 999.5)},
          h_particle_multiplicity_{make_hist(1000, -0.5, 999.5)},
          h_hit_x_{make_hist(200, -3000., 3000.)},
          h_hit_y_{make_hist(200, -6000., 6000.)},
          h_hit_z_{make_hist(200, -1000., 120000.)},
          h_particle_vtx_x_{make_hist(200, -100., 100.)},
          h_particle_vtx_y_{make_hist(200, -100., 100.)},
          h_particle_vtx_z_{make_hist(200, -100., 1000.)},
          f_hit_multiplicity_{h_hit_multiplicity_},
          f_particle_multiplicity_{h_particle_multiplicity_},
          f_hit_x_{h_hit_x_},
          f_hit_y_{h_hit_y_},
          f_hit_z_{h_hit_z_},
          f_particle_vtx_x_{h_particle_vtx_x_},
          f_particle_vtx_y_{h_particle_vtx_y_},
          f_particle_vtx_z_{h_particle_vtx_z_} {}

    void observe(std::shared_ptr<SimHits> const& sim_hits,
                 std::shared_ptr<SimParticles> const& sim_particles) {
        if (!sim_hits || !sim_particles) {
            return;
        }
        observe_hits(sim_hits);
        auto const& ctxs = ensure_contexts();
        ctxs.particle_multiplicity->Fill(static_cast<double>(sim_particles->size()));
        for (auto const& particle : *sim_particles) {
            ctxs.particle_vtx_x->Fill(particle.vertex[0]);
            ctxs.particle_vtx_y->Fill(particle.vertex[1]);
            ctxs.particle_vtx_z->Fill(particle.vertex[2]);
        }
    }

    // For when sim_particles aren't read: the particle histograms stay empty
    // and aren't written (see the destructor).
    void observe_hits(std::shared_ptr<SimHits> const& sim_hits) {
        if (!sim_hits) {
            return;
        }
        auto const& ctxs = ensure_contexts();
        ctxs.hit_multiplicity->Fill(static_cast<double>(sim_hits->size()));
        for (auto const& hit : *sim_hits) {
            ctxs.hit_x->Fill(hit.position[0]);
            ctxs.hit_y->Fill(hit.position[1]);
            ctxs.hit_z->Fill(hit.position[2]);
        }
    }

    ~SimTruthHistogrammer() {
        fill_contexts_.clear();
        file_service_->put("h_sim_hit_multiplicity", "Simulated hits per window;N;Windows",
                           *h_hit_multiplicity_);
        file_service_->put("h_sim_hit_x", "Simulated hit x position;x [mm];Entries", *h_hit_x_);
        file_service_->put("h_sim_hit_y", "Simulated hit y position;y [mm];Entries", *h_hit_y_);
        file_service_->put("h_sim_hit_z", "Simulated hit z position;z [mm];Entries", *h_hit_z_);
        if (!with_particles_) {
            return;
        }
        file_service_->put("h_sim_particle_multiplicity",
                           "Simulated particles per window;N;Windows", *h_particle_multiplicity_);
        file_service_->put("h_sim_particle_vtx_x",
                           "Simulated particle vtx x position;x [mm];Entries", *h_particle_vtx_x_);
        file_service_->put("h_sim_particle_vtx_y",
                           "Simulated particle vtx y position;y [mm];Entries", *h_particle_vtx_y_);
        file_service_->put("h_sim_particle_vtx_z",
                           "Simulated particle vtx z position;z [mm];Entries", *h_particle_vtx_z_);
    }

   private:
    struct FillContexts {
        std::shared_ptr<ContextD> hit_multiplicity, particle_multiplicity;
        std::shared_ptr<ContextD> hit_x, hit_y, hit_z;
        std::shared_ptr<ContextD> particle_vtx_x, particle_vtx_y, particle_vtx_z;
    };

    FillContexts& ensure_contexts() {
        auto& ctxs = fill_contexts_.local();
        if (!ctxs.hit_multiplicity) {
            ctxs.hit_multiplicity = f_hit_multiplicity_.CreateFillContext();
            ctxs.particle_multiplicity = f_particle_multiplicity_.CreateFillContext();
            ctxs.hit_x = f_hit_x_.CreateFillContext();
            ctxs.hit_y = f_hit_y_.CreateFillContext();
            ctxs.hit_z = f_hit_z_.CreateFillContext();
            ctxs.particle_vtx_x = f_particle_vtx_x_.CreateFillContext();
            ctxs.particle_vtx_y = f_particle_vtx_y_.CreateFillContext();
            ctxs.particle_vtx_z = f_particle_vtx_z_.CreateFillContext();
        }
        return ctxs;
    }

    std::shared_ptr<HistoFileService> file_service_;
    bool with_particles_;
    std::shared_ptr<HistD> h_hit_multiplicity_, h_particle_multiplicity_;
    std::shared_ptr<HistD> h_hit_x_, h_hit_y_, h_hit_z_, h_particle_vtx_x_, h_particle_vtx_y_,
        h_particle_vtx_z_;
    FillerD f_hit_multiplicity_, f_particle_multiplicity_;
    FillerD f_hit_x_, f_hit_y_, f_hit_z_, f_particle_vtx_x_, f_particle_vtx_y_, f_particle_vtx_z_;
    tbb::enumerable_thread_specific<FillContexts> fill_contexts_;
};

// No-op observer for benchmarking pure framework overhead.
class RecoNoop {
   public:
    void observe(SpectrometerTracks const&, UpstreamTaggerObjects const&,
                 SurroundTaggerObjects const&, CalorimeterObjects const&,
                 TimingDetectorObjects const&, std::shared_ptr<SimHits> const&,
                 std::shared_ptr<SimParticles> const&) {}
    void observe_without_particles(SpectrometerTracks const&, UpstreamTaggerObjects const&,
                                   SurroundTaggerObjects const&, CalorimeterObjects const&,
                                   TimingDetectorObjects const&, std::shared_ptr<SimHits> const&) {}
    void observe_tracks_only(SpectrometerTracks const&, UpstreamTaggerObjects const&,
                             SurroundTaggerObjects const&, CalorimeterObjects const&,
                             TimingDetectorObjects const&) {}
};

void register_rec_output(ModuleProxy const& m, phlex::configuration const& config) {
    using namespace phlex;

    auto const mode = config.get<std::string>("mode", std::string{"reco"});
    auto const rntuple_file =
        config.get<std::string>("rntuple_file", std::string{"reconstructed_objects.root"});
    auto const histo_file =
        config.get<std::string>("histo_file", std::string{"reco_validation.root"});
    auto const isSim = config.get<bool>("simulation", false);
    // Must match read_digitised_hits' sim_particles.
    auto const simParticles = isSim && config.get<bool>("sim_particles", false);

    if (mode != "reco" && mode != "noop") {
        throw std::runtime_error("Unknown rec_output_module mode: '" + mode +
                                 "' (expected 'reco' or 'noop')");
    }

    // Recreating the histogram file at teardown would truncate the RNTuple
    // output if both are configured to the same path.
    if (std::filesystem::weakly_canonical(rntuple_file) ==
        std::filesystem::weakly_canonical(histo_file)) {
        throw std::runtime_error(
            "rec_output_module: rntuple_file and histo_file must "
            "differ (both resolve to '" +
            rntuple_file + "')");
    }

    // Shorthand for the selectors below, built from string literals.
    auto selector = [](char const* creator, char const* layer, char const* suffix) {
        return product_selector{.creator = phlex::experimental::identifier{creator},
                                .layer = phlex::experimental::identifier{layer},
                                .suffix = phlex::experimental::identifier{suffix}};
    };

    auto const passthrough = [&](char const* suffix) {
        return selector("rntuple_source", "window", suffix);
    };

    // The reconstructed collections, each named once: the noop observer, the
    // RNTuple writers and the histogrammers below all take them from here.
    auto const tracks = selector("resolve_tracks", "window", "track_fit_result");
    auto const ubt_reco = selector("upstream_tagger_reco", "window", "upstream_tagger_reco");
    auto const sbt_reco = selector("surround_tagger_reco", "window", "surround_tagger_reco");
    auto const calo_reco = selector("calorimeter_reco", "window", "calorimeter_reco");
    auto const time_det_reco = selector("timing_detector_reco", "window", "timing_detector_reco");

    // Registers a phlex observer under `name`, wired to the single
    // `sel` input selector — collapses the repeated
    // `writer.observe(...).input_family(...)` pattern below to one line
    // per writer method.
    auto const register_writer = [](auto& target, char const* name, auto member_ptr,
                                    product_selector sel) {
        target.observe(name, member_ptr, concurrency::unlimited).input_family(std::move(sel));
    };

    if (mode == "noop") {
        // Every variant observes all the reconstructed collections, plus
        // whichever truth collections are read; RecoNoop has one method per
        // variant since phlex matches inputs to the method's parameters.
        auto const inputs = [&](auto... truth) {
            return std::array{tracks, ubt_reco, sbt_reco, calo_reco, time_det_reco, truth...};
        };
        auto const noop = m.make<RecoNoop>();
        if (simParticles) {
            noop.observe("noop", &RecoNoop::observe, concurrency::unlimited)
                .input_family(inputs(passthrough("sim_hits"), passthrough("sim_particles")));
        } else if (isSim) {
            noop.observe("noop", &RecoNoop::observe_without_particles, concurrency::unlimited)
                .input_family(inputs(passthrough("sim_hits")));
        } else {
            noop.observe("noop", &RecoNoop::observe_tracks_only, concurrency::unlimited)
                .input_family(inputs());
        }
        return;
    }

    // What goes into the provenance record beyond the counts; phlex gives a
    // module only its own block, so the workflow passes these on.
    ProvenanceConfig provenance{
        .run_info = config.get<std::string>("run_info", std::string{}),
        .input_files = config.get<std::vector<std::string>>("input_files", {}),
        .pot = config.get_if_present<double>("pot"),
        .max_windows = config.get_if_present<std::uint64_t>("max_windows"),
        .external_files = config.get<std::map<std::string, std::string>>("external_files", {}),
    };
    if (provenance.pot && !(*provenance.pot > 0.0)) {
        throw std::runtime_error("rec_output_module: pot must be positive");
    }
    // Record the database the geometry provider loads, which need not be at the
    // configured path.
    if (auto const geometry = provenance.external_files.find("geometry");
        geometry != provenance.external_files.end()) {
        geometry->second = resolve_geometry_db(geometry->second);
    }

    auto writer = m.make<RecOutputWriter>(rntuple_file, isSim, simParticles, std::move(provenance));

    register_writer(writer, "write_spectrometer_tracks",
                    &RecOutputWriter::write<SHiP::TrackFitResult>, tracks);
    register_writer(writer, "write_upstream_tagger", &RecOutputWriter::write<SHiP::UBTHit>,
                    ubt_reco);
    register_writer(writer, "write_surround_tagger", &RecOutputWriter::write<SHiP::SBTHit>,
                    sbt_reco);
    register_writer(writer, "write_calorimeter", &RecOutputWriter::write<SHiP::CaloHit>, calo_reco);
    register_writer(writer, "write_timing_detector", &RecOutputWriter::write<SHiP::TimeDetHit>,
                    time_det_reco);

    if (isSim) {
        register_writer(writer, "write_sim_hits", &RecOutputWriter::write_sim<SHiP::SimHit>,
                        passthrough("sim_hits"));
        if (simParticles) {
            register_writer(writer, "write_sim_particles",
                            &RecOutputWriter::write_sim<SHiP::SimParticle>,
                            passthrough("sim_particles"));
        }
    }

    // One shared output file; each histogrammer below Put()s its own
    // histograms into it at its own destruction (see HistoFileService).
    auto const histo_file_service = std::make_shared<HistoFileService>(histo_file);

    auto spectrometer_histo = m.make<SpectrometerHistogrammer>(histo_file_service);
    register_writer(spectrometer_histo, "validate_spectrometer", &SpectrometerHistogrammer::observe,
                    tracks);

    auto ubt_histo = m.make<UpstreamTaggerHistogrammer>(histo_file_service);
    register_writer(ubt_histo, "validate_upstream_tagger", &UpstreamTaggerHistogrammer::observe,
                    ubt_reco);

    auto sbt_histo = m.make<SurroundTaggerHistogrammer>(histo_file_service);
    register_writer(sbt_histo, "validate_surround_tagger", &SurroundTaggerHistogrammer::observe,
                    sbt_reco);

    auto calo_histo = m.make<CalorimeterHistogrammer>(histo_file_service);
    register_writer(calo_histo, "validate_calorimeter", &CalorimeterHistogrammer::observe,
                    calo_reco);

    auto time_det_histo = m.make<TimingDetectorHistogrammer>(histo_file_service);
    register_writer(time_det_histo, "validate_timing_detector",
                    &TimingDetectorHistogrammer::observe, time_det_reco);

    if (isSim) {
        auto const sim_truth_histo = m.make<SimTruthHistogrammer>(histo_file_service, simParticles);
        if (simParticles) {
            sim_truth_histo
                .observe("validate_sim_truth", &SimTruthHistogrammer::observe,
                         concurrency::unlimited)
                .input_family(passthrough("sim_hits"), passthrough("sim_particles"));
        } else {
            sim_truth_histo
                .observe("validate_sim_truth", &SimTruthHistogrammer::observe_hits,
                         concurrency::unlimited)
                .input_family(passthrough("sim_hits"));
        }
    }
}

}  // namespace

}  // namespace SHiP::trout

PHLEX_REGISTER_ALGORITHMS(m, config) {
    SHiP::trout::register_rec_output(m, config);
}
