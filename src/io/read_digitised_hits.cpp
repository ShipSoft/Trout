// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// read_digitised_hits.cpp — Phlex source and driver plugin
//
// Reads shannon's digitised-hit output (one RNTuple per detector type, each
// a flat record-per-hit stream — SHiP has no discrete "event", just a
// continuous hit stream, so there's no on-disk event boundary) and cuts it
// into time windows (see io/TimeWindow.hpp), one per "window"-layer
// data cell. Each detector's hit collection for a window is its own typed
// product, plus a pass-through copy of the raw SimHits (and, with
// sim_particles: true, SimParticles).
//
// The plugin registers two things:
//   - a phlex source (DigitisedHitsSource), which scans the input once and
//     owns the resulting TimeWindowing, and provides the products;
//   - a driver, which is handed that source (the workflow's driver block
//     names it in uses_sources) and emits one data cell per window it owns.
// So the windows are worked out in one place and the driver can't disagree
// with the reader about how many there are.
//
// Hits are never loaded whole. A first pass over just the time columns finds
// which stretches of time hold detector hits, each of which gets a window, and
// how far out of time order each RNTuple is (io/DigitisedTimeScan.hpp).
// Each RNTuple is then read in one of two ways:
//
//   - streamed, if no entry is more than max_lag_ns earlier than an entry
//     before it: read forward once into a buffer holding only the hits of
//     windows not yet served. Each window reads ahead by the lag the first
//     pass measured for that RNTuple, not by max_lag_ns, which only chooses
//     the mode (a generous max_lag_ns on a sorted file must not make the
//     first window buffer the whole RNTuple). Memory is about one owned slice plus that
//     detector's padding. This suits large runs, whose hits shannon writes
//     roughly in time order.
//   - indexed, otherwise: keep a time-sorted (time, entry) index, about 16
//     bytes per hit, and read each window's entries directly. This suits
//     small runs, where every event starts at nearly the same time and file
//     order says little about hit time.
//
// Each collection is given for the window's owned slice widened by that
// detector's time padding (DigitisedTimeScan.hpp). Only the straw-tube hits
// (and their ids) are padded today, since tracking needs the hits around what
// it owns as context. Every other collection gets exactly the owned slice, so
// each of those hits is read and written out exactly once.

#include "io/DigitisedTimeScan.hpp"
#include "io/TimeLag.hpp"
#include "io/TimeWindow.hpp"
#include "phlex/concurrency.hpp"
#include "phlex/configuration.hpp"
#include "phlex/core/product_selector.hpp"
#include "phlex/core/provider_node.hpp"
#include "phlex/driver.hpp"
#include "phlex/model/algorithm_name.hpp"
#include "phlex/model/data_cell_index.hpp"
#include "phlex/model/fixed_hierarchy.hpp"
#include "phlex/model/identifier.hpp"
#include "phlex/model/product_specification.hpp"
#include "phlex/model/products.hpp"
#include "phlex/model/type_id.hpp"
#include "phlex/source.hpp"

#include <ROOT/RNTupleReader.hxx>
#include <ROOT/RNTupleView.hxx>
#include <TROOT.h>
#include <tuple>

#include <SHiP/SimHit.hpp>
#include <SHiP/SimParticle.hpp>
#include <SHiP/detectors/CaloHit.hpp>
#include <SHiP/detectors/SBTHit.hpp>
#include <SHiP/detectors/StrawTubesHit.hpp>
#include <SHiP/detectors/TimeDetHit.hpp>
#include <SHiP/detectors/UBTHit.hpp>
#include <algorithm>
#include <cstdint>
#include <deque>
#include <format>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <spdlog/spdlog.h>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using SHiP::trout::time_field;
using SHiP::trout::TimePadding;
using SHiP::trout::TimeWindow;
using SHiP::trout::TimeWindowing;

// Hands out the hits of one RNTuple a window at a time, streamed or indexed
// (see the top of this file), optionally with each hit's entry index in the
// RNTuple: a stable id for the hit across overlapping windows. A window's
// hits (and ids, in the same order) come in file order. Not thread-safe:
// SharedWindows below locks it.
//
// Streamed mode assumes windows are asked for roughly in order. Serving
// window i reads up to its padded end plus the measured lag, and the buffer
// is only pruned below the first window not yet served. So asking for a late
// window first buffers every hit up to it, the whole RNTuple for the last
// window, and that memory stays until the earlier windows have been served.
// Indexed mode has no such cost. Like pending_ in SharedWindows below, this
// needs backpressure from phlex to bound.
//
// phlex (0.4.3) doesn't promise the order. The driver yields windows in
// order, but the node routing them to providers (framework_graph's
// index_receiver_) has unlimited concurrency and the router takes no lock,
// so a serial provider gets windows in arrival order, not yield order. In
// practice the two agree: that node is lightweight, so TBB routes each
// window inline before the next is produced. Out of order costs memory, not
// correctness; from_stream warns if a window comes well ahead of the first
// unserved one, so it shows up if it ever happens.
template <typename Hit>
class WindowedStream {
   public:
    struct Window {
        std::shared_ptr<std::vector<Hit>> hits;
        std::shared_ptr<std::vector<std::uint64_t>> ids;  ///< Null unless with_ids
    };

    WindowedStream(std::string const& input_file, std::string const& ntuple_name, char const* time,
                   TimeWindowing const& windowing, double max_lag, TimePadding padding,
                   bool indexed, bool with_ids)
        : name_{ntuple_name},
          reader_{ROOT::RNTupleReader::Open(ntuple_name, input_file)},
          time_view_{reader_->GetView<double>(time)},
          hit_view_{reader_->GetView<Hit>("hit")},
          n_entries_{reader_->GetNEntries()},
          windowing_{windowing},
          max_lag_{max_lag},
          padding_{padding},
          indexed_{indexed},
          with_ids_{with_ids},
          served_(windowing.size(), false) {
        if (indexed_) {
            index_.reserve(n_entries_);
            for (ROOT::NTupleSize_t i = 0; i < n_entries_; ++i) {
                index_.push_back(IndexEntry{time_view_(i), i});
            }
            std::ranges::sort(index_, [](IndexEntry const& a, IndexEntry const& b) {
                return std::tie(a.time, a.entry) < std::tie(b.time, b.entry);
            });
        }
    }

    Window window(std::size_t i) {
        // at() throws past the last window, so from_stream's served_[i] is
        // always in range.
        auto const range = windowing_.at(i).padded(padding_);
        return indexed_ ? from_index(range.lo, range.hi) : from_stream(i, range.lo, range.hi);
    }

   private:
    struct Entry {
        double time;
        ROOT::NTupleSize_t entry;
        Hit hit;
    };
    struct IndexEntry {
        double time;
        ROOT::NTupleSize_t entry;
    };

    Window empty_window() const {
        return Window{.hits = std::make_shared<std::vector<Hit>>(),
                      .ids = with_ids_ ? std::make_shared<std::vector<std::uint64_t>>() : nullptr};
    }

    Window from_index(double lo, double hi) {
        auto const first = std::ranges::lower_bound(index_, lo, {}, &IndexEntry::time);
        auto const last = std::ranges::lower_bound(first, index_.end(), hi, {}, &IndexEntry::time);
        // Read in file order: friendlier to ROOT's cluster cache than time
        // order, and the same order a streamed window would have.
        std::vector<ROOT::NTupleSize_t> entries;
        entries.reserve(static_cast<std::size_t>(last - first));
        for (auto it = first; it != last; ++it) {
            entries.push_back(it->entry);
        }
        std::ranges::sort(entries);

        auto out = empty_window();
        out.hits->reserve(entries.size());
        for (auto const e : entries) {
            out.hits->push_back(hit_view_(e));
        }
        if (out.ids) {
            out.ids->assign(entries.begin(), entries.end());
        }
        return out;
    }

    Window from_stream(std::size_t i, double lo, double hi) {
        // The buffer may already be pruned past this window, so a repeat
        // would silently return only part of it (see SharedWindows).
        if (served_[i]) {
            throw std::logic_error(std::format(
                "read_digitised_hits: {} window {} requested twice; each product's provider "
                "must ask for each window once",
                name_, i));
        }
        // Once per stream: if it happens it likely keeps happening, and the
        // first instance is what says the assumption above doesn't hold.
        if (i > first_unserved_ + kOutOfOrderWarnWindows && !warned_out_of_order_) {
            warned_out_of_order_ = true;
            spdlog::warn(
                "read_digitised_hits: {} window {} requested while window {} is still unserved; "
                "streamed reading buffers every hit in between until it is (warned once per "
                "RNTuple)",
                name_, i, first_unserved_);
        }
        read_through(hi);

        auto out = empty_window();
        for (auto const& e : buffer_) {
            if (e.time >= lo && e.time < hi) {
                out.hits->push_back(e.hit);
                if (out.ids) {
                    out.ids->push_back(e.entry);
                }
            }
        }

        served_[i] = true;
        while (first_unserved_ < served_.size() && served_[first_unserved_]) {
            ++first_unserved_;
        }
        if (first_unserved_ == served_.size()) {
            buffer_.clear();
        } else {
            // Nothing earlier than the padded range of the first window still
            // to be served is needed again. The buffer is in file order,
            // which is only roughly time order, so this can't just pop from
            // the front.
            double const cutoff = windowing_.at(first_unserved_).padded(padding_).lo;
            std::erase_if(buffer_, [cutoff](Entry const& e) { return e.time < cutoff; });
        }
        return out;
    }

    // Reads forward until every entry earlier than hi has been read: until
    // the latest time read is more than max_lag_ past hi (to the end for the
    // last window, hi = +inf). max_lag_ is the lag the first pass measured,
    // the largest in the file, so that is enough. Both tests use the scan's
    // arithmetic (TimeLag.hpp), so they agree with it exactly.
    void read_through(double hi) {
        while (next_ < n_entries_ && !SHiP::trout::read_past(max_time_read_, hi, max_lag_)) {
            double const t = time_view_(next_);
            // Can't happen when the first pass chose streaming (it is the
            // scan's own test), but this is what guarantees no hit is
            // silently dropped.
            if (SHiP::trout::time_lag(max_time_read_, t) > max_lag_) {
                throw std::runtime_error(std::format(
                    "read_digitised_hits: {} entry {} at {} ns is {} ns earlier than one already "
                    "read, more than the {} ns the first pass measured (did the file change?)",
                    name_, next_, t, SHiP::trout::time_lag(max_time_read_, t), max_lag_));
            }
            max_time_read_ = std::max(max_time_read_, t);
            buffer_.push_back(Entry{t, next_, hit_view_(next_)});
            ++next_;
        }
    }

    std::string name_;
    std::unique_ptr<ROOT::RNTupleReader> reader_;
    ROOT::RNTupleView<double> time_view_;
    ROOT::RNTupleView<Hit> hit_view_;
    ROOT::NTupleSize_t n_entries_;

    TimeWindowing windowing_;
    double max_lag_;
    TimePadding padding_;
    bool indexed_;
    bool with_ids_;

    // Indexed mode.
    std::vector<IndexEntry> index_;

    // Streamed mode.
    // How far ahead of the first unserved window a request may be before
    // from_stream warns. A neighbouring swap only buffers a window or two
    // more; this flags real disorder, not that.
    static constexpr std::size_t kOutOfOrderWarnWindows = 2;
    bool warned_out_of_order_{false};
    ROOT::NTupleSize_t next_{0};
    double max_time_read_{-std::numeric_limits<double>::infinity()};
    std::deque<Entry> buffer_;
    std::vector<bool> served_;
    std::size_t first_unserved_{0};
};

// One RNTuple's WindowedStream, shared by the up to two products read from
// it: the hits, and (straw tubes only, today) their ids. So the RNTuple is
// opened, indexed and read once however many of them are consumed.
//
// The two products' providers are separate phlex nodes and may run at the
// same time, so every access takes mutex_. Whichever provider asks for window
// i first reads it, holding the lock, and leaves the other half in pending_
// for the other provider, which then just picks it up. Each provider asks
// for each window once, so pending_ only holds windows one provider has
// reached and the other hasn't yet.
//
// "Once" holds because phlex (0.4.3, make_computational_edges.cpp) never
// makes two provider nodes for one product. A consumer input whose selector
// matches an earlier input's reuses that input's provider node, without
// calling create_providers. Otherwise a bundle for a product already provided
// has the same provider name (its creator, rntuple_source:read_<suffix>), and
// phlex refuses to build the graph. If that ever changed, a second request
// for a window throws (here, or in WindowedStream::from_stream) or, indexed
// without ids, is served again in full: never a partial window.
//
// phlex can't serialise implicit providers with a resource token
// (provider_bundle has no way to ask for one), hence the mutex.
//
// Known limitation: nothing bounds pending_. phlex doesn't appear to limit
// data cells in flight (the driver can yield every window up front), and two
// serial providers aren't scheduled fairly, so if the ids provider runs far
// ahead, pending_ holds a padded hit vector per window it leads by, and
// memory grows with the input rather than the windowing. The leader does the
// reading and the follower only takes from pending_, so the gap tends to
// close, but nothing guarantees it. This is one case of the job-wide lack of
// backpressure (providers can likewise run ahead of tracking), which is
// phlex's to bound. The local fix is one combined hits+ids product
// (prepare_measurements is the only ids consumer and always takes both),
// which removes pending_. Don't make one provider wait for the other: with
// no fairness guarantee that can deadlock.
template <typename Hit>
class SharedWindows {
    using Window = typename WindowedStream<Hit>::Window;

   public:
    using StreamFactory = std::function<std::unique_ptr<WindowedStream<Hit>>(bool with_ids)>;

    explicit SharedWindows(StreamFactory make_stream) : make_stream_{std::move(make_stream)} {}

    // Recorded while phlex builds the graph, which is before any window is
    // read, so the stream is made knowing which halves are consumed. Only
    // when both are does a window's other half need keeping for later.
    void want_hits() { want_hits_ = true; }
    void want_ids() { want_ids_ = true; }

    std::shared_ptr<std::vector<Hit>> hits(std::size_t i) { return take<&Window::hits>(i); }
    std::shared_ptr<std::vector<std::uint64_t>> ids(std::size_t i) { return take<&Window::ids>(i); }

   private:
    template <auto Half>
    auto take(std::size_t i) {
        std::scoped_lock const lock{mutex_};
        if (auto const it = pending_.find(i); it != pending_.end()) {
            auto half = std::move(it->second.*Half);
            pending_.erase(it);
            // Only possible if one provider asked for the same window twice.
            if (!half) {
                throw std::logic_error(
                    std::format("read_digitised_hits: window {} of one product read twice", i));
            }
            return half;
        }
        if (!stream_) {
            stream_ = make_stream_(want_ids_);
        }
        auto window = stream_->window(i);
        auto half = std::move(window.*Half);
        if (want_hits_ && want_ids_) {
            pending_.emplace(i, std::move(window));
        }
        return half;
    }

    StreamFactory make_stream_;
    bool want_hits_{false};
    bool want_ids_{false};

    std::mutex mutex_;
    std::unique_ptr<WindowedStream<Hit>> stream_;
    std::map<std::size_t, Window> pending_;
};

// The creator every consumer selects these products by (creator =
// "rntuple_source"). Each product is made by its own algorithm under it,
// rntuple_source:read_<suffix>, because phlex names an implicit provider
// after its product's creator and allows only one product per creator. A
// selector's creator matches either half of the name, so consumers needn't
// change.
constexpr char const* kCreator = "rntuple_source";

struct SourceSettings {
    std::string input_file;
    std::string layer;
    std::string stage;
    bool simulation{false};
    bool sim_particles{false};
    double step_ns{2000.0};
    double max_lag_ns{1000.0};
};

// Scans the input once at construction and owns the resulting windowing, so
// the driver below takes the number of windows from here rather than working
// it out again. Each product's provider is only made when some consumer asks
// phlex for that product, and each RNTuple's WindowedStream (its
// RNTupleReader and, in indexed mode, its index) only when a window of it is
// first read. Products read from the same RNTuple share one stream.
class DigitisedHitsSource final : public phlex::source {
   public:
    explicit DigitisedHitsSource(SourceSettings settings)
        : settings_{std::move(settings)},
          ntuples_{SHiP::trout::digitised_ntuples(settings_.simulation, settings_.sim_particles)},
          scan_{SHiP::trout::scan_input(settings_.input_file, ntuples_, settings_.step_ns)} {
        auto const& windowing = scan_.windowing;
        spdlog::info(
            "read_digitised_hits: detector hits span [{}, {}] ns, giving {} windows with hits, "
            "in steps of {} ns",
            scan_.all.min, scan_.all.max, windowing.size(), settings_.step_ns);

        for (auto const& ntuple : ntuples_) {
            padding_[ntuple.name] = ntuple.padding;
            spdlog::info(
                "read_digitised_hits: {} is padded by {} ns before and {} ns after the "
                "owned slice",
                ntuple.name, ntuple.padding.before_ns, ntuple.padding.after_ns);
        }

        for (auto const& [name, scan] : scan_.per_ntuple) {
            indexed_[name] = scan.max_lag > settings_.max_lag_ns;
            spdlog::info("read_digitised_hits: {} is up to {} ns out of time order, so it is {}",
                         name, scan.max_lag,
                         indexed_[name] ? "indexed (more than max_lag_ns)" : "streamed");
        }
    }

    TimeWindowing const& windowing() const { return scan_.windowing; }
    std::string const& layer() const { return settings_.layer; }

    phlex::provider_bundles create_providers(phlex::product_selector const& selector) override {
        phlex::provider_bundles bundles;

        offer<TimeWindow>(bundles, selector, "window", phlex::concurrency::unlimited,
                          [windowing = scan_.windowing] {
                              return [windowing](phlex::data_cell_index const& id) {
                                  return windowing.at(id.number());
                              };
                          });

        offer_hits<SHiP::UBTHit>(bundles, selector, "ubt_hits");
        offer_hits<SHiP::SBTHit>(bundles, selector, "sbt_hits");
        offer_hits<SHiP::StrawTubesHit>(bundles, selector, "straw_tubes_hits");
        offer_hit_ids<SHiP::StrawTubesHit>(bundles, selector, "straw_tubes_hit_ids",
                                           "straw_tubes_hits");
        offer_hits<SHiP::CaloHit>(bundles, selector, "calorimeter_hits");
        offer_hits<SHiP::TimeDetHit>(bundles, selector, "timing_detector_hits");
        if (settings_.simulation) {
            offer_hits<SHiP::SimHit>(bundles, selector, "sim_hits");
        } else {
            reject_unread<SHiP::SimHit>(selector, "sim_hits", "`simulation: true`");
        }
        if (settings_.simulation && settings_.sim_particles) {
            offer_hits<SHiP::SimParticle>(bundles, selector, "sim_particles");
        } else {
            reject_unread<SHiP::SimParticle>(selector, "sim_particles",
                                             "`simulation: true` and `sim_particles: true`");
        }

        return bundles;
    }

   private:
    // Adds a provider of `suffix` to `bundles` if `selector` asks for it.
    // make_function is only called then, so nothing is opened for a product
    // no consumer reads.
    template <typename Product, typename MakeFunction>
    void offer(phlex::provider_bundles& bundles, phlex::product_selector const& selector,
               std::string const& suffix, phlex::concurrency max_concurrency,
               MakeFunction make_function) const {
        using namespace phlex::experimental;  // product_ptr, product_for
        auto spec = spec_for<Product>(suffix);
        if (!matches(selector, spec)) {
            return;
        }
        bundles.push_back(phlex::provider_bundle{
            .provider_function = [f = make_function()](phlex::data_cell_index const& id)
                -> product_ptr { return product_for(f(id)); },
            .max_concurrency = max_concurrency,
            .spec = std::move(spec),
            .layer = settings_.layer,
            .stage = settings_.stage});
    }

    // The specification of the product `suffix`, as offer() provides it.
    template <typename Product>
    static phlex::experimental::product_specification spec_for(std::string const& suffix) {
        using namespace phlex::experimental;
        algorithm_name creator{identifier{kCreator}, identifier{"read_" + suffix}};
        return product_specification{std::move(creator), identifier{suffix},
                                     make_type_id<Product>()};
    }

    bool matches(phlex::product_selector const& selector,
                 phlex::experimental::product_specification const& spec) const {
        using phlex::experimental::identifier;
        return selector.match(spec, identifier{settings_.layer}, identifier{settings_.stage});
    }

    // For a truth RNTuple this configuration doesn't read: if `selector` asks
    // for it, fail now naming the flag (`needs`) it takes, rather than leave
    // phlex to report an unresolved product that doesn't mention it. Only a
    // selector that would match the product if it were read gets here, so
    // other sources' products are unaffected. phlex doesn't tell a source
    // which node asked.
    template <typename Hit>
    void reject_unread(phlex::product_selector const& selector, std::string const& suffix,
                       char const* needs) const {
        if (matches(selector, spec_for<std::shared_ptr<std::vector<Hit>>>(suffix))) {
            throw std::invalid_argument(std::format(
                "read_digitised_hits: a node requires '{}', which is only read with {} in this "
                "source's configuration (the rntuple_source block of the workflow)",
                suffix, needs));
        }
    }

    // The SharedWindows of `ntuple_name`, made on first use, so the hits and
    // ids products of one RNTuple share it. Each name only ever holds one
    // Hit type, which is what makes the cast back safe.
    template <typename Hit>
    std::shared_ptr<SharedWindows<Hit>> shared_windows(std::string const& ntuple_name) {
        auto& slot = shared_[ntuple_name];
        if (!slot) {
            slot = std::make_shared<SharedWindows<Hit>>([this, ntuple_name](bool with_ids) {
                return std::make_unique<WindowedStream<Hit>>(
                    settings_.input_file, ntuple_name, time_field<Hit>, scan_.windowing,
                    scan_.per_ntuple.at(ntuple_name).max_lag, padding_.at(ntuple_name),
                    indexed_.at(ntuple_name), with_ids);
            });
        }
        return std::static_pointer_cast<SharedWindows<Hit>>(slot);
    }

    // `ntuple_name`'s hits, provided under the same name. The provider
    // returns the shared_ptr itself, so consumers share one copy of the
    // window's hits rather than each getting their own. Serial, so one
    // product's windows are read one at a time.
    template <typename Hit>
    void offer_hits(phlex::provider_bundles& bundles, phlex::product_selector const& selector,
                    std::string const& ntuple_name) {
        offer<std::shared_ptr<std::vector<Hit>>>(
            bundles, selector, ntuple_name, phlex::concurrency::serial, [&, this] {
                auto const windows = shared_windows<Hit>(ntuple_name);
                windows->want_hits();
                return [windows](phlex::data_cell_index const& id) {
                    return windows->hits(id.number());
                };
            });
    }

    // The entry ids of `ntuple_name`'s hits, provided as `suffix`, in the
    // same order as the hits. Read from the same stream as the hits.
    template <typename Hit>
    void offer_hit_ids(phlex::provider_bundles& bundles, phlex::product_selector const& selector,
                       std::string const& suffix, std::string const& ntuple_name) {
        offer<std::shared_ptr<std::vector<std::uint64_t>>>(
            bundles, selector, suffix, phlex::concurrency::serial, [&, this] {
                auto const windows = shared_windows<Hit>(ntuple_name);
                windows->want_ids();
                return [windows](phlex::data_cell_index const& id) {
                    return windows->ids(id.number());
                };
            });
    }

    SourceSettings settings_;
    std::vector<SHiP::trout::DigitisedNtuple> ntuples_;
    SHiP::trout::InputTimeScan scan_;
    std::map<std::string, TimePadding> padding_;
    std::map<std::string, bool> indexed_;
    // SharedWindows<Hit> per RNTuple name, type-erased since Hit differs.
    std::map<std::string, std::shared_ptr<void>> shared_;
};

}  // namespace

PHLEX_REGISTER_SOURCE(s, config) {
    // Each collection's provider is serial, but phlex runs different
    // providers at the same time, so several RNTuple readers deserialise
    // dictionary-backed SHiP types on different threads at once. That needs
    // ROOT's global state (TClass, streamer info) locked. Idempotent, and must
    // happen before any reader is opened.
    ROOT::EnableThreadSafety();

    SourceSettings settings;
    settings.input_file = config.get<std::string>("input_file");
    settings.layer = config.get<std::string>("layer");
    // Implicit providers must name a real stage ("CURRENT" is rejected), and
    // a source can't see the job's, so the workflow passes it.
    settings.stage = config.get<std::string>("stage");
    if (settings.stage.empty() || settings.stage == "CURRENT") {
        throw std::invalid_argument(
            "read_digitised_hits: 'stage' must name the job's stage (e.g. 'reconstruction'); "
            "'CURRENT' is reserved");
    }
    settings.simulation = config.get<bool>("simulation", false);
    // Off by default: aegir keeps every Geant4 particle, which can be orders
    // of magnitude more entries than all the hits together, and nothing in
    // reconstruction uses them.
    settings.sim_particles = settings.simulation && config.get<bool>("sim_particles", false);
    settings.step_ns = config.get<double>("step_ns", 2000.0);
    settings.max_lag_ns = config.get<double>("max_lag_ns", 1000.0);
    if (!(settings.max_lag_ns >= 0.0)) {
        throw std::invalid_argument("read_digitised_hits: max_lag_ns must be >= 0");
    }

    // Registered under the workflow's label for this source, which is what
    // the driver block's uses_sources names.
    auto const name = config.get<std::string>("module_label");
    s.add_source<DigitisedHitsSource>(name, std::move(settings));
}

// Emits one data cell per time window of the source named in the driver
// block's uses_sources, so the count comes straight from the source's scan.
PHLEX_REGISTER_DRIVER(d, config) {
    auto const layer = config.get<std::string>("layer", std::string{"window"});

    // Optional cap, to process just the first part of the input.
    std::optional<std::size_t> max_windows;
    if (auto const cap = config.get_if_present<std::int64_t>("max_windows")) {
        if (*cap < 1) {
            throw std::invalid_argument("read_digitised_hits: driver max_windows must be >= 1");
        }
        max_windows = static_cast<std::size_t>(*cap);
    }

    // phlex matches the first parameter's type exactly, so the cursor (a cheap,
    // copyable view) is taken by value rather than const&. The source comes
    // second, from uses_sources.
    return d.driver(
        // The job is listed as a layer of its own: phlex only tells a fold that
        // the job is over, so that it can hand on its result, for the layers of
        // the hierarchy.
        phlex::fixed_hierarchy{std::vector<std::vector<std::string>>{{"job"}, {"job", layer}}},
        [layer, max_windows](phlex::data_cell_cursor job, DigitisedHitsSource const& input) {
            if (input.layer() != layer) {
                throw std::invalid_argument(std::format(
                    "read_digitised_hits: the driver emits '{}' data cells but its source "
                    "provides '{}'",
                    layer, input.layer()));
            }

            std::size_t n_windows = input.windowing().size();
            spdlog::info("read_digitised_hits: driver emits {} '{}' data cells", n_windows, layer);
            if (max_windows && *max_windows < n_windows) {
                spdlog::info(
                    "read_digitised_hits: max_windows limits this to the first {} of {} windows",
                    *max_windows, n_windows);
                n_windows = *max_windows;
            }
            for (std::size_t i = 0; i < n_windows; ++i) {
                job.yield_child(layer, i);
            }
        });
}
