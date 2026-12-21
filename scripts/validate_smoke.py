#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
#
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Validate the smoke-test outputs of the digitisation workflow.

Checks that the digitised-output file contains all per-detector RNTuples and
that the validation file contains all histograms, each with entries.

Given the input file as well, also checks that the spectrometer tracking
found every generated track and nothing else: make_test_input writes each
track's four straw-tube hits consecutively, one per station, and each must
come back as exactly one output track built from exactly those four hits, even
though time windows overlap. It also checks that the overlapping windows write every simulated
hit and particle out exactly once.

Given another output as well, also checks that every RNTuple, tracks
included, holds exactly the same entries in both: streamed and indexed reading
must agree.

Tracks are identified by their hits' positions and measured times. With
--expect-noise-failure, the input has an out-of-time noise hit (track_id -1)
next to each track's station-3 hit, which tracking can't reject yet (see
scripts/smoke.sh). A track that took its noise hit in place of its own is
then expected and only reported, and so are tracks matching no generated
track: ghosts combining hits of neighbouring tracks, which resolve_tracks
keeps once a real track has swapped a hit for its noise hit (issue #83).
Tracks missing for any other reason are still errors. Neither swaps nor
ghosts is an error too, so the flag is removed once tracking handles the
noise. Duplicates are always errors.

Also checks that the provenance records the job and copies the input's
record as its ancestor.

With --limited <results.root> <input.root> <geometry.db>, only checks the
provenance of a job stopped by max_windows: the PoT is unset, and the geometry
is the given file.
"""

import collections
import os
import sys

import numpy as np
import ROOT

NTUPLES = [
    "calorimeter",
    "surround_tagger",
    "spectrometer_tracks",
    "timing_detector",
    "upstream_tagger",
    "sim_hits",
    "sim_particles"
]

HISTOGRAMS = [
    "h_upstream_tagger_multiplicity",
    "h_surround_tagger_multiplicity",
    "h_spectrometer_track_multiplicity",
    "h_calorimeter_multiplicity",
    "h_timing_detector_multiplicity",
    "h_sim_hit_multiplicity",
    "h_sim_particle_multiplicity",
    "h_sim_hit_x",
    "h_sim_hit_y",
    "h_sim_hit_z",
    "h_ref_x",
    "h_ref_y",
    "h_ref_z",
    "h_sim_particle_vtx_x",
    "h_sim_particle_vtx_y",
    "h_sim_particle_vtx_z",
]


def check_ntuples(path):
    errors = []
    for name in NTUPLES:
        try:
            reader = ROOT.RNTupleReader.Open(name, path)
        except Exception as e:
            errors.append(f"{path}: cannot open RNTuple '{name}': {e}")
            continue
        if reader.GetNEntries() == 0:
            errors.append(f"{path}: RNTuple '{name}' has no entries")
    return errors


def check_histograms(path):
    # TFile.Open reports failure through nullptr/IsZombie rather than a
    # Python exception.
    file = ROOT.TFile.Open(path)
    if not file or file.IsZombie():
        return [f"{path}: cannot open file"]
    errors = []
    for name in HISTOGRAMS:
        hist = file.Get(name)
        if not hist:
            errors.append(f"{path}: missing histogram '{name}'")
        elif hist.GetEntries() == 0:
            errors.append(f"{path}: histogram '{name}' has no entries")
    file.Close()
    return errors


HITS_PER_TRACK = 4  # one straw-tube hit per tracking station


def check_provenance(path, input_path, limited=False, geometry=None):
    ROOT.gSystem.Load("libSHiPDataModelIO")
    ROOT.gInterpreter.Declare('#include "SHiP/io/Provenance.hpp"')
    provenance = ROOT.SHiP.io.read_provenance(path)
    if provenance.jobs.size() != 1:
        return [f"provenance: expected 1 job record, got {provenance.jobs.size()}"]
    if provenance.ancestors.size() != 1:
        return [f"provenance: expected 1 ancestor, got {provenance.ancestors.size()}"]
    job = provenance.jobs[0]
    parent = provenance.ancestors[0]
    errors = []

    def expect(name, got, want):
        if got != want:
            errors.append(f"provenance {name}: got {got!r}, expected {want!r}")

    expect("producer", str(job.producer), "Trout")
    expect("ancestor producer", str(parent.producer), "make_test_input")
    expect("parents", [str(u) for u in job.parent_job_uuids], [str(parent.job_uuid)])
    expect("input_files", [str(f) for f in job.input_files], [input_path])
    parent_pot = parent.pot.value() if parent.pot.has_value() else None
    expect("pot", job.pot.value() if job.pot.has_value() else None,
           None if limited else parent_pot)
    if geometry is not None:
        files = {str(role): str(file) for role, file in job.external_files}
        expect("geometry file", files.get("geometry"), geometry)
    if not job.external_md5.count("geometry"):
        errors.append("provenance external_md5: no 'geometry'")
    if not job.versions.count("trout"):
        errors.append("provenance versions: no 'trout'")
    return errors


def hit_key(xs, ys, ts):
    """Order-independent key for a track's hits, robust to float noise.

    Measured time is part of it, so two hits at the same place but different
    times (a track's own hit and an out-of-time noise hit) are told apart.
    """
    return tuple(sorted(zip(np.round(xs, 3), np.round(ys, 3), np.round(ts, 3))))


OUTPUT_COLUMNS = ["hit.input_measurements_x", "hit.input_measurements_y",
                  "hit.input_measurements_t", "hit.fitted_measurements_x",
                  "hit.fitted_measurements_y", "hit.ref_loc"]


def found_tracks(output_path):
    """The output's tracks, each as the key of the hits it was built from.

    The output's measurements are local to their station's plane, the input's
    hits global. The plane's centre is the difference between the track's
    global position on its reference surface (ref_loc) and the local one
    there: that surface is the first station, whose state is written last.
    The stations are unrotated and share one transverse centre, which isn't
    on the beam axis in every geometry version.
    """
    tracks = ROOT.RDataFrame("spectrometer_tracks", output_path).AsNumpy(OUTPUT_COLUMNS)

    def key(xs, ys, ts, fitted_xs, fitted_ys, ref_loc):
        # Rounded to drop the subtraction's float noise.
        centre_x = round(ref_loc[0] - np.asarray(fitted_xs)[-1], 6)
        centre_y = round(ref_loc[1] - np.asarray(fitted_ys)[-1], 6)
        return hit_key(np.asarray(xs) + centre_x, np.asarray(ys) + centre_y, np.asarray(ts))

    return collections.Counter(key(*columns)
                               for columns in zip(*(tracks[c] for c in OUTPUT_COLUMNS)))


def generated_tracks(input_path):
    """The input's tracks as (key, noise variant key or None), or an error.

    make_test_input writes each track's four straw-tube hits consecutively,
    one per station, and its noise hit (track id -1), if any, right after
    them. The noise variant is the track with its hit at the noise hit's
    station replaced by the noise hit: what tracking returns when it takes
    the noise hit in place of the track's own.
    """
    hits = ROOT.RDataFrame("straw_tubes_hits", input_path).AsNumpy(
        ["hit.rec_hit.position", "hit.rec_hit.time", "hit.rec_hit.track_id"])
    positions = np.array([np.asarray(p) for p in hits["hit.rec_hit.position"]])
    times = np.asarray(hits["hit.rec_hit.time"])
    track_ids = np.asarray(hits["hit.rec_hit.track_id"])

    def key(indices):
        return hit_key(positions[indices, 0], positions[indices, 1], times[indices])

    tracks = []  # (hit indices, noise hit index or None)
    pending = []
    for i, track_id in enumerate(track_ids):
        if track_id >= 0:
            pending.append(i)
            if len(pending) == HITS_PER_TRACK:
                tracks.append((pending, None))
                pending = []
        elif pending or not tracks or tracks[-1][1] is not None:
            return None, f"{input_path}: noise hit {i} doesn't follow a complete track"
        else:
            tracks[-1] = (tracks[-1][0], i)
    if pending or not tracks:
        return None, (f"{input_path}: expected a multiple of {HITS_PER_TRACK} on-track "
                      f"straw-tube hits, found {np.count_nonzero(track_ids >= 0)}")

    result = []
    for indices, noise in tracks:
        variant = None
        if noise is not None:
            at_station = [i for i in indices if positions[i, 2] == positions[noise, 2]]
            if len(at_station) != 1:
                return None, f"{input_path}: noise hit {noise} is at no station of its track"
            variant = key([noise if i == at_station[0] else i for i in indices])
        result.append((key(indices), variant))
    return result, None


def check_truth(output_path, input_path, expect_noise_failure=False):
    tracks, error = generated_tracks(input_path)
    if error:
        return [error]
    generated = collections.Counter(genuine for genuine, _ in tracks)
    found = found_tracks(output_path)

    # Counter subtraction keeps only positive counts, so each generated track
    # needs its own output track, even if another track has the same hits.
    # Copies are counted apart from matching: a key that matches no generated
    # track is one unmatched track, and any copy of it beyond the first is a
    # duplicate, like an extra copy of a generated track.
    n_generated = sum(generated.values())
    surplus = found - generated
    duplicated = sum(n if key in generated else n - 1 for key, n in surplus.items())
    unmatched = {key for key in surplus if key not in generated}
    missing = generated - found

    # A noise substitution: a generated track missing, and its noise variant
    # found in its place. Only these are what the noise input is expected to
    # cause; any other missing or unmatched track is an error regardless.
    substituted = 0
    for genuine, variant in tracks:
        if variant in unmatched and missing[genuine] > 0:
            unmatched.discard(variant)
            missing[genuine] -= 1
            substituted += 1
    n_missing = sum(n for n in missing.values() if n > 0)
    n_noise = sum(1 for _, variant in tracks if variant is not None)
    print(f"spectrometer tracking: found {n_generated - n_missing - substituted} of "
          f"{n_generated} generated tracks ({substituted} took their noise hit, "
          f"{n_missing} missing otherwise, {len(unmatched)} other hit combinations, "
          f"{duplicated} duplicates, {n_noise} noise hits in the input)")
    errors = []
    if duplicated:
        errors.append(f"{output_path}: {duplicated} extra copies of tracks")
    if n_missing:
        errors.append(f"{output_path}: {n_missing} of {n_generated} generated tracks "
                      "were not reconstructed, not even with a noise hit")
    # Expected with the noise input until tracking handles it (issue #83).
    noise_errors = []
    if substituted:
        noise_errors.append(f"{output_path}: {substituted} of {n_generated} tracks took the "
                            "out-of-time noise hit in place of their own")
    if unmatched:
        noise_errors.append(f"{output_path}: {len(unmatched)} tracks match no generated "
                            "track nor one with its noise hit")
    if not expect_noise_failure:
        return errors + noise_errors
    for error in noise_errors:
        print(f"expected failure: {error}")
    if not noise_errors:
        errors.append(f"{output_path}: tracking now rejects the noise hits; drop "
                      "--expect-noise-failure from scripts/smoke.sh")
    return errors


def entries(path, name):
    """RNTuple `name`'s column names and its entries, as a multiset.

    Each entry is the tuple of all its fields (arrays as tuples), so two
    collections compare equal only if they hold the same objects the same
    number of times. NaN is replaced by a marker, since NaN != NaN would make
    identical entries differ.
    """
    df = ROOT.RDataFrame(name, path)
    names = [str(c) for c in df.GetColumnNames()]
    # Leaf fields only: a field with sub-fields (e.g. the whole "hit" object,
    # which some ROOT versions list too) is fully covered by them.
    columns = sorted(c for c in names if not any(o.startswith(c + ".") for o in names))
    data = df.AsNumpy(columns)

    def value(v):
        if isinstance(v, (float, np.floating)):
            return "nan" if np.isnan(v) else float(v)
        if isinstance(v, np.generic):
            return v.item()
        if isinstance(v, (int, bool, str)):
            return v
        return tuple(value(x) for x in v)

    n = len(data[columns[0]]) if columns else 0
    return columns, collections.Counter(tuple(value(data[c][i]) for c in columns)
                                        for i in range(n))


def compare_entries(name, path, reference_path, what):
    """Errors if RNTuple `name` doesn't hold the same entries in both files."""
    columns, found = entries(path, name)
    reference_columns, reference = entries(reference_path, name)
    if columns != reference_columns:
        return [f"{path}: '{name}' has fields {columns}, {reference_columns} in {what}"]
    if found == reference:
        return []
    absent = sum((reference - found).values())
    extra = sum((found - reference).values())
    return [f"{path}: '{name}' differs from {what}: {absent} of its {sum(reference.values())} "
            f"entries absent, {extra} entries not in it"]


def check_written_once(output_path, input_path):
    """Windows overlap, but each hit is owned by one, so comes out exactly once.

    Compares every field of every entry, with multiplicities, so a dropped
    object can't be hidden by a duplicated one.
    """
    errors = []
    for name in ("sim_hits", "sim_particles"):
        errors += compare_entries(name, output_path, input_path, "the input")
    return errors


def check_same_output(output_path, other_path):
    """Streamed and indexed reading must give the same reconstruction.

    Every RNTuple, tracks included, must hold exactly the same entries: both
    modes give each window the same hits in the same order, and tracks are
    ranked deterministically, so the outputs differ only in write order.
    """
    errors = []
    for name in NTUPLES:
        errors += compare_entries(name, output_path, other_path, other_path)
    return errors


if __name__ == "__main__":
    if sys.argv[1:2] == ["--limited"]:
        if len(sys.argv) != 5:
            print(f"usage: {sys.argv[0]} --limited <results.root> <input.root> <geometry.db>",
                  file=sys.stderr)
            sys.exit(2)
        errors = check_provenance(sys.argv[2], sys.argv[3], limited=True, geometry=sys.argv[4])
        for error in errors:
            print(error, file=sys.stderr)
        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(1 if errors else 0)
    expect_noise_failure = "--expect-noise-failure" in sys.argv[1:]
    args = [arg for arg in sys.argv[1:] if arg != "--expect-noise-failure"]
    if len(args) not in (2, 3, 4) or (expect_noise_failure and len(args) < 3):
        print(f"usage: {sys.argv[0]} [--expect-noise-failure] <smoke_results.root> "
              "<reco_validation.root> [input.root [other_results.root]]", file=sys.stderr)
        sys.exit(2)
    errors = check_ntuples(args[0]) + check_histograms(args[1])
    if len(args) >= 3:
        errors += check_truth(args[0], args[2], expect_noise_failure)
        errors += check_written_once(args[0], args[2])
        errors += check_provenance(args[0], args[2])
    if len(args) == 4:
        errors += check_same_output(args[0], args[3])
    for error in errors:
        print(error, file=sys.stderr)
    sys.stdout.flush()
    sys.stderr.flush()
    # Skip interpreter shutdown to dodge a PyROOT RNTuple teardown crash.
    os._exit(1 if errors else 0)
