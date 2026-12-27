#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
#
# SPDX-License-Identifier: LGPL-3.0-or-later

# Quick smoke test for CI: generate all inputs (geometry DB, field map,
# simulation-like hits), run the reconstruction workflow end to end, and
# check that the outputs were produced. Self-contained: everything comes
# from the pixi environment and this repository.
set -euo pipefail

# Geometry DB from the installed shipgeometry package.
build_geometry -o smoke_geometry.db

# Constant zero field over the field-map volume: make_test_input generates
# straight-line tracks, so a field-free propagation matches them exactly.
generate_constant_fieldmap smoke_field.root smoke_field 0 0 0 -4000 4000 -4000 4000 0 100000
# The reconstruction reads it through a placement manifest, the way it reads the
# ship-field-maps one by default.
cat >smoke_placements.json <<'EOF'
{
  "format_version": 1,
  "maps": {"smoke_field": {"file": "smoke_field.root"}},
  "magnets": [
    {"name": "Spectrometer", "volume_pattern": "/SHiP/magnet", "map": "smoke_field"}
  ]
}
EOF

# Ten events 1 us apart, spanning several of the default 2 us time windows.
"./${TROUT_BUILD_DIR:-build}/make_test_input" smoke_input.root 10 1000
# Ten events 100 s apart. Not hours, because the check compares times to 1e-3 ns,
# which a double cannot hold for much later times.
"./${TROUT_BUILD_DIR:-build}/make_test_input" smoke_sparse_input.root 10 1e11
# The first input again, with a noise hit along each track, 200 ns late: more than the
# 100 ns spread of an event's tracks, so it is out of time for all of them.
# Expected to fail the truth check for now: the CKF accepts hits within
# +-2 us of the predicted time (io/StrawTiming.hpp) and picks the nearest in
# space, so the noise hit usually replaces the track's own. Seeding pairs hits
# by time alone, and a ghost made of hits of neighbouring tracks then shares
# too few hits with the real track to be dropped. Fixing this needs realistic
# seeding, a proper straw geometry and straw timing (issue #83).
"./${TROUT_BUILD_DIR:-build}/make_test_input" smoke_noise_input.root 10 1000 200

# Remove outputs from previous runs so stale files cannot pass the checks.
rm -f smoke_reco_output.root smoke_reco_validation.root
rm -f smoke_indexed_output.root smoke_indexed_validation.root
rm -f smoke_sparse_output.root smoke_sparse_validation.root
rm -f smoke_noise_output.root smoke_noise_validation.root
rm -f smoke_limited_output.root

# Runs a workflow and checks that the reader read the straw-tube hits as
# expected ("streamed" or "indexed"), so that comparing the two runs below
# can't end up comparing one mode with itself.
run_workflow() {
    local log
    log=$(mktemp)
    phlex -c "$1" 2>&1 | tee "$log"
    if ! grep -q "straw_tubes_hits is up to .* so it is $2" "$log"; then
        echo "$1: straw_tubes_hits were not $2" >&2
        rm -f "$log"
        exit 1
    fi
    if ! check_tracking_report "$log"; then
        echo "$1: wrong tracking report" >&2
        rm -f "$log"
        exit 1
    fi
    rm -f "$log"
}

# The tracking reports its totals from nodes that run once the job is over, so
# each report must appear exactly once. The totals count a hit or seed once per
# time window, so they depend on the windowing and are not fixed here; what
# must hold is that they add up. The smoke inputs put every hit on a station,
# so none may be dropped.
check_tracking_report() {
    local log=$1 n hits_line ckf_line
    n=$(grep -c "spectrometer_tracking: .* straw-tube hits became measurements" "$log" || true)
    if [ "$n" -ne 1 ]; then
        echo "expected one hit report, found $n" >&2
        return 1
    fi
    n=$(grep -c "spectrometer_tracking: .* CKF candidates:" "$log" || true)
    if [ "$n" -ne 1 ]; then
        echo "expected one CKF report, found $n" >&2
        return 1
    fi
    hits_line=$(sed -E -n 's/.*spectrometer_tracking: ([0-9]+) of ([0-9]+) straw-tube hits became measurements \(([0-9]+) with no station in reach, ([0-9]+) not on.*/\1 \2 \3 \4/p' "$log")
    ckf_line=$(sed -E -n 's/.*spectrometer_tracking: ([0-9]+) seeds \([0-9]+ without track parameters\) gave ([0-9]+) CKF candidates: ([0-9]+) with too few hits, ([0-9]+) failed refits \([0-9]+ of them with non-finite results\), ([0-9]+) fitted.*/\1 \2 \3 \4 \5/p' "$log")
    if [ -z "$hits_line" ] || [ -z "$ckf_line" ]; then
        echo "could not parse the tracking report" >&2
        return 1
    fi
    local measured hits no_station off_surface
    read -r measured hits no_station off_surface <<<"$hits_line"
    if [ "$hits" -eq 0 ] || [ "$measured" -ne "$hits" ] || [ "$no_station" -ne 0 ] || [ "$off_surface" -ne 0 ]; then
        echo "hits: $measured of $hits became measurements ($no_station with no station, $off_surface off surface)" >&2
        return 1
    fi
    local seeds candidates too_few failed fitted
    read -r seeds candidates too_few failed fitted <<<"$ckf_line"
    if [ "$seeds" -eq 0 ] || [ "$fitted" -eq 0 ] || [ $((too_few + failed + fitted)) -ne "$candidates" ]; then
        echo "CKF: $seeds seeds, $candidates candidates = $too_few too few + $failed failed + $fitted fitted?" >&2
        return 1
    fi
}

run_workflow workflows/smoke.jsonnet streamed
run_workflow workflows/smoke_indexed.jsonnet indexed
run_workflow workflows/smoke_sparse.jsonnet streamed
run_workflow workflows/smoke_noise.jsonnet streamed

# The same geometry, but only to be found through SHIPGEOMETRY_ROOT.
mkdir -p smoke_geometry_root/share/geometry
cp smoke_geometry.db smoke_geometry_root/share/geometry/smoke_installed_geometry.db
SHIPGEOMETRY_ROOT=$PWD/smoke_geometry_root run_workflow workflows/smoke_limited.jsonnet streamed

for f in smoke_reco_output.root smoke_reco_validation.root \
    smoke_indexed_output.root smoke_indexed_validation.root \
    smoke_sparse_output.root smoke_sparse_validation.root \
    smoke_noise_output.root smoke_noise_validation.root \
    smoke_limited_output.root; do
    if ! [ -s "$f" ]; then
        echo "missing output: $f" >&2
        exit 1
    fi
done
python scripts/validate_smoke.py smoke_reco_output.root smoke_reco_validation.root smoke_input.root
python scripts/validate_smoke.py smoke_indexed_output.root smoke_indexed_validation.root \
    smoke_input.root smoke_reco_output.root
python scripts/validate_smoke.py smoke_sparse_output.root smoke_sparse_validation.root \
    smoke_sparse_input.root
python scripts/validate_smoke.py --expect-noise-failure smoke_noise_output.root \
    smoke_noise_validation.root smoke_noise_input.root
python scripts/validate_smoke.py --limited smoke_limited_output.root smoke_input.root \
    "$PWD/smoke_geometry_root/share/geometry/smoke_installed_geometry.db"
echo "Smoke test OK"
