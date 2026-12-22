// SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
//
// SPDX-License-Identifier: LGPL-3.0-or-later

// Unit test for the CKF measurement selector (NearestInTimeGate,
// SpectrometerMeasurements.hpp). The selector is a template over the track
// state proxy, so a minimal fake state stands in for the CKF's: no geometry,
// propagation or track container needed.
//
// The case it exists for: the CKF's predicted time can run past the seed's
// allowed range [s - HTS, s + F + HTS] (fit_seed). A hit beyond that range,
// inside the time gate and spatially closer than an allowed hit, must not win:
// whether a window holds it depends on the window's padding, so letting it
// compete would make a seed's candidates depend on which window ran it.
//
// Times are given in ns and converted to ACTS units (Acts::UnitConstants::ns,
// not 1: ACTS measures time in mm, c = 1), as the selector sees them.

#include "IndexSourceLink.hpp"
#include "detectors/spectrometer/SpectrometerMeasurements.hpp"
#include "io/StrawTiming.hpp"

#include <Acts/Definitions/Algebra.hpp>
#include <Acts/Definitions/TrackParametrization.hpp>
#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/SourceLink.hpp>
#include <Acts/Geometry/GeometryIdentifier.hpp>
#include <Acts/Utilities/Logger.hpp>

#include <cstddef>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

namespace {

using SHiP::trout::IndexSourceLink;
using SHiP::trout::kStrawHitTimeSelectionNs;
using SHiP::trout::kStrawMaxFlightNs;
using SHiP::trout::NearestInTimeGate;
using Measurement = SHiP::trout::SpectrometerMeasurements::Measurement;

int failures = 0;

void check(bool ok, std::string const& what) {
    if (!ok) {
        ++failures;
        std::fprintf(stderr, "FAIL: %s\n", what.c_str());
    }
}

// The parts of a CKF track state the selector reads.
struct FakeState {
    Acts::BoundVector pred;
    Acts::SourceLink sourceLink;
    Acts::Vector2 measured;

    Acts::BoundVector predicted() const { return pred; }
    Acts::SourceLink getUncalibratedSourceLink() const { return sourceLink; }
    template <std::size_t N>
    Acts::Vector2 calibrated() const {
        return measured;
    }
};

// A seed at s = 0 whose prediction has run to predTime, at (0, 0) on the
// surface. The hits are given as (time, loc0) at loc1 = 0, so loc0 is the
// distance from the prediction.
struct Hit {
    double time;
    double loc0;
};

constexpr double kNs = Acts::UnitConstants::ns;
constexpr double kHts = kStrawHitTimeSelectionNs * kNs;
constexpr double kF = kStrawMaxFlightNs * kNs;
constexpr double kInfinity = std::numeric_limits<double>::infinity();

// The selected hit's position in `hits`, or -1 if none was selected.
int select(std::vector<Hit> const& hits, double predTime, double allowedLo, double allowedHi) {
    std::vector<Measurement> measurements;
    std::vector<FakeState> states;
    for (std::size_t i = 0; i < hits.size(); ++i) {
        Measurement m{};
        m.time = hits[i].time;
        measurements.push_back(m);
        Acts::BoundVector pred = Acts::BoundVector::Zero();
        pred[Acts::eBoundTime] = predTime;
        states.push_back(
            FakeState{.pred = pred,
                      .sourceLink = Acts::SourceLink{IndexSourceLink{
                          Acts::GeometryIdentifier{}, static_cast<ActsExamples::Index>(i)}},
                      .measured = Acts::Vector2{hits[i].loc0, 0.0}});
    }
    NearestInTimeGate const selector{
        .measurements = &measurements, .allowedLo = allowedLo, .allowedHi = allowedHi};
    bool isOutlier = true;
    auto const result = selector.select(states, isOutlier, Acts::getDummyLogger());
    check(result.ok(), "select returns a result");
    check(!isOutlier, "select never flags an outlier");
    auto const first = result.value().first;
    auto const last = result.value().second;
    if (first == last) {
        return -1;
    }
    check(last - first == 1, "select picks at most one hit");
    // The selector swaps its pick to the front; its source link says which.
    return static_cast<int>(first->getUncalibratedSourceLink().get<IndexSourceLink>().index());
}

// The seed's allowed range (fit_seed) for s = 0.
constexpr double kLo = -kHts;
constexpr double kHi = kF + kHts;

// The prediction has run past s + F. An allowed hit and a closer hit beyond
// the range are both in the time gate: the allowed one is picked. Without the
// range, the closer one would be: the case the range exists for.
void closer_hit_beyond_range() {
    double const pred = kF + (0.5 * kHts);
    std::vector<Hit> const hits{{.time = kHi - kNs, .loc0 = 5.0}, {.time = kHi + kNs, .loc0 = 1.0}};
    check(select(hits, pred, kLo, kHi) == 0,
          "beyond range: the allowed hit wins over a closer one beyond the range");
    check(select(hits, pred, -kInfinity, kInfinity) == 1,
          "beyond range: without the range, the closer hit wins (the window-dependent case)");
}

// The same at the lower edge (not reachable while the prediction only grows
// from s, but the range is enforced on both sides). The prediction is set
// below s so that both hits are in the time gate.
void closer_hit_before_range() {
    double const pred = -0.5 * kHts;
    std::vector<Hit> const hits{{.time = kLo + kNs, .loc0 = 5.0}, {.time = kLo - kNs, .loc0 = 1.0}};
    check(select(hits, pred, kLo, kHi) == 0,
          "before range: the allowed hit wins over a closer one before the range");
    check(select(hits, pred, -kInfinity, kInfinity) == 1,
          "before range: without the range, the closer hit wins");
}

// Only a hit beyond the range is in the gate: nothing is picked, as if the
// window had never held it.
void only_hit_beyond_range() {
    std::vector<Hit> const hits{{.time = kHi + kNs, .loc0 = 1.0}};
    check(select(hits, kHi, kLo, kHi) == -1, "only beyond range: no hit is picked");
}

// The time gate still applies inside the range, and the range bounds are
// inclusive.
void gate_and_bounds() {
    std::vector<Hit> const outOfGate{{.time = 0.0, .loc0 = 1.0}, {.time = kHi, .loc0 = 5.0}};
    check(select(outOfGate, kHi, kLo, kHi) == 1,
          "gate: an allowed hit outside the time gate is not picked");
    std::vector<Hit> const atEdges{{.time = kLo, .loc0 = 2.0}, {.time = kHi, .loc0 = 3.0}};
    check(select(atEdges, 0.0, kLo, kHi) == 0, "bounds: a hit at the lower bound is allowed");
    check(select(atEdges, kHi, kLo, kHi) == 1, "bounds: a hit at the upper bound is allowed");
}

// Among allowed in-gate hits, the spatially nearest wins, whatever the order.
void nearest_wins() {
    std::vector<Hit> const hits{{.time = 10.0 * kNs, .loc0 = 3.0},
                                {.time = 20.0 * kNs, .loc0 = -1.0},
                                {.time = 30.0 * kNs, .loc0 = 2.0}};
    check(select(hits, 0.0, kLo, kHi) == 1, "nearest: the spatially nearest hit wins");
    check(select({}, 0.0, kLo, kHi) == -1, "nearest: no hits, nothing picked");
}

}  // namespace

int main() {
    closer_hit_beyond_range();
    closer_hit_before_range();
    only_hit_beyond_range();
    gate_and_bounds();
    nearest_wins();
    if (failures == 0) {
        std::puts("test_ckf_selector: all checks passed");
    }
    return failures == 0 ? 0 : 1;
}
