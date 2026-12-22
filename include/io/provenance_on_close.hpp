// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#pragma once

// The provenance record (SHiP::JobProvenance) of a reconstruction output,
// written through data-model's SHiP::DataModelIO when the output is closed.

#include <SHiP/JobProvenance.hpp>
#include <SHiP/io/Provenance.hpp>
#include <atomic>
#include <boost/json.hpp>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <map>
#include <optional>
#include <spdlog/spdlog.h>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace SHiP::trout {

// What the workflow tells the output module about the job, for its provenance
// record. phlex gives a module only its own configuration block, so anything
// from the rest of the job reaches it through here.
struct ProvenanceConfig {
    // The whole job configuration as JSON.
    std::string run_info;
    // The digitised files the job reconstructed; their provenance is copied
    // into this file's ancestors.
    std::vector<std::string> input_files;
    // Protons on target, if the inputs do not all say or only part of them
    // was reconstructed.
    std::optional<double> pot;
    // The driver's limit on the time windows, if it has one.
    std::optional<std::uint64_t> max_windows;
    // Files the job depends on, by role; hashed when the record is written.
    std::map<std::string, std::string> external_files;
};

// Seeds the configuration sets: every `seed` or `*_seed` integer of a source
// or module block, keyed by block name, or by "<block>.<key>" for a `*_seed`.
inline std::map<std::string, std::uint64_t> configured_seeds(std::string const& run_info) {
    std::map<std::string, std::uint64_t> seeds;
    if (run_info.empty()) {
        return seeds;
    }
    auto const job = boost::json::parse(run_info);
    if (!job.is_object()) {
        return seeds;
    }
    for (auto const& group : job.as_object()) {
        if (!group.value().is_object()) {
            continue;
        }
        for (auto const& block : group.value().as_object()) {
            if (!block.value().is_object()) {
                continue;
            }
            for (auto const& member : block.value().as_object()) {
                std::string_view const key = member.key();
                bool const is_seed = key == "seed" || key.ends_with("_seed");
                if (!is_seed || !(member.value().is_int64() || member.value().is_uint64())) {
                    continue;
                }
                std::string name{block.key()};
                if (key != "seed") {
                    name += '.';
                    name += key;
                }
                // The record holds unsigned seeds; leave a negative one out
                // rather than lose the whole record.
                if (member.value().is_int64() && member.value().get_int64() < 0) {
                    spdlog::warn("rec_output_module: seed {} = {} is negative, not recorded", name,
                                 member.value().get_int64());
                    continue;
                }
                seeds.emplace(std::move(name), member.value().to_number<std::uint64_t>());
            }
        }
    }
    return seeds;
}

// Writes the provenance record when destroyed. RecOutputWriter declares it
// first, so it outlives the RNTuple writers and the file, and the record is
// appended once the reconstructed objects are committed. The counts are data
// cells (time windows).
class ProvenanceOnClose {
   public:
    ProvenanceOnClose(std::string filename, ProvenanceConfig config)
        : filename_{std::move(filename)}, config_{std::move(config)} {}

    ProvenanceOnClose(ProvenanceOnClose const&) = delete;
    ProvenanceOnClose& operator=(ProvenanceOnClose const&) = delete;
    ProvenanceOnClose(ProvenanceOnClose&&) = delete;
    ProvenanceOnClose& operator=(ProvenanceOnClose&&) = delete;

    void count_cell() { cells_.fetch_add(1, std::memory_order_relaxed); }

    // Call once the output file is set up. Until then the destructor writes
    // nothing: a writer that failed to set up must not get a record.
    void arm() { armed_ = true; }

    ~ProvenanceOnClose() noexcept {
        if (!armed_) {
            return;
        }
        try {
            write();
        } catch (std::exception const& e) {
            try {
                spdlog::error("rec_output_module: failed to write provenance to '{}': {}",
                              filename_, e.what());
            } catch (...) {
                (void)std::fputs("rec_output_module: logging an error failed\n", stderr);
            }
        }
    }

   private:
    void write() const {
        auto job = SHiP::io::make_job_provenance("Trout");
        job.versions.emplace("trout", TROUT_VERSION);
        job.config = config_.run_info;
        job.seeds = configured_seeds(config_.run_info);
        job.external_files = config_.external_files;
        for (auto const& [role, path] : config_.external_files) {
            job.external_md5.emplace(role, SHiP::io::file_md5(path));
        }

        std::vector<SHiP::JobProvenance> ancestors;
        std::vector<SHiP::JobProvenance> parents;
        for (auto const& input : config_.input_files) {
            auto const provenance = SHiP::io::read_provenance(input);
            if (provenance.jobs.empty()) {
                spdlog::warn("rec_output_module: input '{}' has no provenance", input);
            }
            parents.insert(parents.end(), provenance.jobs.begin(), provenance.jobs.end());
            SHiP::io::add_input(job, ancestors, input, provenance);
        }
        // The PoT the reconstructed sample corresponds to is that of its
        // inputs; the configuration can supply it for inputs without it. A job
        // that reached max_windows may have left out part of its input, so
        // the inputs' PoT is not taken over.
        auto const cells = cells_.load();
        bool const limited = config_.max_windows && cells >= *config_.max_windows;
        job.pot = config_.pot;
        if (!job.pot && !limited) {
            job.pot = SHiP::io::sum_counts(parents).pot;
        }
        // The driver's window count does not reach this module, so a complete
        // input of exactly max_windows windows lands here too.
        if (!job.pot && limited) {
            spdlog::warn(
                "rec_output_module: the job reached max_windows ({}), so the inputs' PoT is "
                "not recorded; set pot in the configuration if the input was complete",
                *config_.max_windows);
        }

        job.n_events_processed = cells;
        job.n_events_written = cells;

        SHiP::io::write_provenance(filename_, job, ancestors);
        spdlog::info("rec_output_module: wrote provenance to '{}'", filename_);
    }

    std::string filename_;
    ProvenanceConfig config_;
    std::atomic<std::uint64_t> cells_{0};
    bool armed_{false};
};

}  // namespace SHiP::trout
