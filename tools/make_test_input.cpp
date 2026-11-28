// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// make_test_input.cpp — deterministic simulation-like input for smoke tests
//
// Writes one RNTuple per detector type (sim_particles, sim_hits, ubt_hits,
// sbt_hits, straw_tubes_hits, calorimeter_hits, timing_detector_hits), each
// a flat record-per-hit stream — the same shape shannon's
// digitised_output_module.cpp writes and read_digitised_hits.cpp reads (see
// TypedHitWriter/TypedHitWriters in typed_rntuple_writer.hpp) — so trout's
// reconstruction can be smoke tested without Geant4, aegir, or shannon.

#include "io/typed_rntuple_writer.hpp"

#include <SHiP/SimHit.hpp>
#include <SHiP/SimParticle.hpp>
#include <SHiP/detectors/CaloHit.hpp>
#include <SHiP/detectors/SBTHit.hpp>
#include <SHiP/detectors/StrawTubesHit.hpp>
#include <SHiP/detectors/TimeDetHit.hpp>
#include <SHiP/detectors/UBTHit.hpp>
#include <SHiP/detectors/detector_id.hpp>
#include <SHiP/io/Provenance.hpp>
#include <SHiP/random/philox_rng.hpp>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <limits>
#include <memory>
#include <string>

using SHiP::trout::NamedHit;
using SHiP::trout::RNTupleFileService;
using SHiP::trout::TypedHitWriters;

// Global z positions [mm] of the four straw-tube stations
// (/SHiP/trackers/station_1..4 in the geometry DB).
constexpr std::array<double, 4> stat_z = {84070, 86070, 93070, 95070};

using SmokeTestWriters = TypedHitWriters<
    NamedHit<"sim_particles", SHiP::SimParticle>, NamedHit<"sim_hits", SHiP::SimHit>,
    NamedHit<"ubt_hits", SHiP::UBTHit>, NamedHit<"sbt_hits", SHiP::SBTHit>,
    NamedHit<"straw_tubes_hits", SHiP::StrawTubesHit>, NamedHit<"calorimeter_hits", SHiP::CaloHit>,
    NamedHit<"timing_detector_hits", SHiP::TimeDetHit>>;

int main(int argc, char* argv[]) {
    std::string const filename = argc > 1 ? argv[1] : "smoke_input.root";
    unsigned long n_events = 10UL;
    if (argc > 2) {
        std::size_t consumed = 0;
        try {
            n_events = std::stoul(argv[2], &consumed);
        } catch (std::exception const&) {
            consumed = 0;
        }
        if (consumed == 0 || argv[2][consumed] != '\0') {
            std::fprintf(stderr, "invalid event count: %s\n", argv[2]);
            return 1;
        }
    }
    // The event loop counts (and seeds the RNG) with a uint32_t.
    if (n_events > std::numeric_limits<std::uint32_t>::max()) {
        std::fprintf(stderr, "n_events out of range: %lu\n", n_events);
        return 1;
    }

    // On the heap so they can be closed before the provenance is appended.
    auto file_service = std::make_unique<RNTupleFileService>(filename);
    auto writers = std::make_unique<SmokeTestWriters>(*file_service);

    constexpr SHiP::detector_id detectors[] = {
        SHiP::detector_id::UpstreamTagger, SHiP::detector_id::SurroundTagger,
        SHiP::detector_id::StrawTubes, SHiP::detector_id::Calorimeter,
        SHiP::detector_id::TimingDetector};

    for (std::uint32_t event = 0; event < n_events; ++event) {
        SHiP::random::PhiloxRng rng{0, 0x7E57DA7A, event};

        auto const n_tracks = 1 + static_cast<int>(rng.uniform(0.0, 3.0));
        for (int track = 0; track < n_tracks; ++track) {
            SHiP::SimParticle particle;
            particle.track_id = track;
            particle.parent_id = -1;
            particle.pdg_code = 13;
            particle.momentum = {rng.uniform(-0.5, 0.5), rng.uniform(-0.5, 0.5),
                                 rng.uniform(10.0, 100.0)};
            particle.energy = particle.momentum[2];
            writers->get<SHiP::SimParticle>().write(particle);

            // Straight-line track through the four straw stations, all hits
            // sharing one time (up to jitter well inside the 5 ns seeding
            // coincidence window), so pattern recognition can actually find
            // it: seeding pairs station-1/station-2 hits by time and requires
            // the implied direction to be forward (generate_seeds.cpp).
            double const z_ref = 0.5 * (stat_z.front() + stat_z.back());
            double const x_ref = rng.uniform(-300.0, 300.0);
            double const y_ref = rng.uniform(-300.0, 300.0);
            double const slope_x = particle.momentum[0] / particle.momentum[2];
            double const slope_y = particle.momentum[1] / particle.momentum[2];
            double const track_time = rng.uniform(0.0, 100.0);

            for (auto const detector : detectors) {
                if (detector == SHiP::detector_id::StrawTubes) {
                    for (double const z : stat_z) {
                        SHiP::SimHit sim_hit;
                        sim_hit.detector_id = static_cast<std::int32_t>(detector);
                        sim_hit.track_id = track;
                        sim_hit.pdg_code = particle.pdg_code;
                        sim_hit.position = {x_ref + slope_x * (z - z_ref) + rng.gaussian(0.0, 1.0),
                                            y_ref + slope_y * (z - z_ref) + rng.gaussian(0.0, 1.0),
                                            z};
                        sim_hit.momentum = particle.momentum;
                        sim_hit.energy_deposit = rng.uniform(0.0, 0.1);
                        sim_hit.time = track_time + rng.uniform(-1.0, 1.0);
                        sim_hit.path_length = rng.uniform(0.0, 10.0);
                        writers->get<SHiP::SimHit>().write(sim_hit);
                        SHiP::StrawTubesHit hit;
                        hit.rec_hit = SHiP::from_sim_hit(sim_hit);
                        writers->get<SHiP::StrawTubesHit>().write(hit);
                    }
                } else {
                    SHiP::SimHit sim_hit;
                    sim_hit.detector_id = static_cast<std::int32_t>(detector);
                    sim_hit.track_id = track;
                    sim_hit.pdg_code = particle.pdg_code;
                    sim_hit.position = {rng.uniform(-500.0, 500.0), rng.uniform(-500.0, 500.0),
                                        rng.uniform(0.0, 10000.0)};
                    sim_hit.momentum = particle.momentum;
                    sim_hit.energy_deposit = rng.uniform(0.0, 0.1);
                    sim_hit.time = rng.uniform(0.0, 100.0);
                    sim_hit.path_length = rng.uniform(0.0, 10.0);
                    writers->get<SHiP::SimHit>().write(sim_hit);

                    switch (detector) {
                        case SHiP::detector_id::UpstreamTagger: {
                            SHiP::UBTHit hit;
                            hit.rec_hit = SHiP::from_sim_hit(sim_hit);
                            writers->get<SHiP::UBTHit>().write(hit);
                            break;
                        }
                        case SHiP::detector_id::SurroundTagger: {
                            SHiP::SBTHit hit;
                            hit.rec_hit = SHiP::from_sim_hit(sim_hit);
                            writers->get<SHiP::SBTHit>().write(hit);
                            break;
                        }
                        case SHiP::detector_id::Calorimeter: {
                            SHiP::CaloHit hit;
                            hit.rec_hit = SHiP::from_sim_hit(sim_hit);
                            writers->get<SHiP::CaloHit>().write(hit);
                            break;
                        }
                        case SHiP::detector_id::TimingDetector: {
                            SHiP::TimeDetHit hit;
                            hit.rec_hit = SHiP::from_sim_hit(sim_hit);
                            writers->get<SHiP::TimeDetHit>().write(hit);
                            break;
                        }
                        default:
                            break;  // StrawTubes handled above
                    }
                }
            }
        }
    }

    writers.reset();       // commits the RNTuples
    file_service.reset();  // closes the file

    // A stand-in for the record Shannon writes, so the smoke test can check
    // that reconstruction copies its input's provenance. One event per PoT.
    auto job = SHiP::io::make_job_provenance("make_test_input");
    job.n_events_processed = n_events;
    job.n_events_written = n_events;
    job.n_events_requested = n_events;
    job.pot = static_cast<double>(n_events);
    SHiP::io::write_provenance(filename, job, {});

    std::printf("Wrote %lu events to %s\n", n_events, filename.c_str());
    return 0;
}
