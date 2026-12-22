// Shared body of the reconstruction workflows (smoke, tracking,
// run_reconstruction): one source per input kind, the spectrometer tracking
// pipeline, optionally the per-subdetector placeholder recos, and the
// output/validation module. Per-workflow files only set the parameters.
function(params)
  // `+ params` keeps unknown keys, so a renamed parameter would otherwise be
  // ignored without a word.
  assert !std.objectHas(params, 'total_spills') && !std.objectHas(params, 'max_spills')
         : 'total_spills and max_spills were replaced by max_windows';
  local p = {
    simulation: true,
    // Also read and write out sim_particles (only with simulation). Off by
    // default: aegir keeps every Geant4 particle, far more than all the hits.
    sim_particles: false,
    // Process only the first max_windows time windows ("window" data cells);
    // null processes every window. Only stretches of time with detector hits
    // get a window.
    max_windows: null,
    // Time windows: the width of the slice each window owns, and how far out
    // of time order (behind the latest hit before it) an RNTuple's hits may
    // be for it to be streamed; beyond that it is read through a time-sorted
    // index instead. Streaming reads ahead only as far as each RNTuple's
    // hits actually lag, not by this value. How much context each detector
    // gets around the owned slice is fixed per detector in C++
    // (io/DigitisedTimeScan.hpp).
    step_ns: 2000,
    max_lag_ns: 1000,
    // Tracks sharing more hits than this are duplicates; the best is kept.
    max_shared_hits: 1,
    // Seeds pair station-1/station-2 hits whose times agree within this, after
    // subtracting the flight time between them. At most the CKF time gate
    // (io/StrawTiming.hpp). 5 ns suits today's MC: shannon doesn't smear straw
    // times, so a track's hits differ only by flight time.
    seed_time_cut_ns: 5,
    // Path to shannon's digitised-hit output (or a make_test_input file).
    input_file: error 'input_file is required',
    db_file: '../geometry/my_ship_geometry.db',
    // Spectrometer field map in the SHiP field-map format. By default the
    // map and its placement come from the placements.json that
    // ship-field-maps installs under $SHIPFIELD_ROOT/share/field/ (`magnet`
    // picks the entry, 'Spectrometer' if omitted). Alternatively give the
    // `file`, the `map` inside it, and an optional `translation` [x, y, z] in
    // mm placing the map's origin in the global frame.
    field: { placements: 'placements.json', magnet: 'Spectrometer' },
    rntuple_file: error 'rntuple_file is required',
    histo_file: null,
    // Include the per-subdetector placeholder reconstruction modules.
    full_reco: true,
    // PoT the output corresponds to, recorded in its provenance. null takes
    // the inputs' PoT, except when the job stops at max_windows.
    pot: null,
  } + params;
  local stage = 'reconstruction';
  local workflow = {
    stage: stage,
    driver: {
      // One "window" data cell per time window of the input. The windows come
      // from rntuple_source below, which scans the file and is handed to the
      // driver (the same plugin) through uses_sources.
      cpp: 'read_digitised_hits',
      uses_sources: ['rntuple_source'],
      layer: 'window',
    } + (if p.max_windows != null then { max_windows: p.max_windows } else {}),

    sources: {
      rntuple_source: {
        cpp: 'read_digitised_hits',
        // A source's products need a stage of their own; keep it the job's.
        stage: stage,
        input_file: p.input_file,
        layer: 'window',
        simulation: p.simulation,
        sim_particles: p.sim_particles,
        step_ns: p.step_ns,
        max_lag_ns: p.max_lag_ns,
      },
    },

    // Built once before any module loads and shared by the algorithms that
    // declare them (phlex resources).
    resources: {
      tracking_geometry: {
        cpp: 'acts_geometry_provider',
        db_file: p.db_file,
      },
      spectrometer_field: { cpp: 'acts_field_provider' } + p.field,
    },

    modules: {
      spectrometer_tracking: {
        cpp: 'spectrometer_tracking',
        layer: 'window',
        max_shared_hits: p.max_shared_hits,
        seed_time_cut_ns: p.seed_time_cut_ns,
      },
      rec_output: {
        cpp: 'rec_output_module',
        rntuple_file: p.rntuple_file,
        simulation: p.simulation,
        sim_particles: p.sim_particles,
      } + (if p.histo_file != null then { histo_file: p.histo_file } else {}),
    } + (
      if p.full_reco then {
        upstream_tagger_reco: { cpp: 'upstream_tagger_reco', layer: 'window' },
        surround_tagger_reco: { cpp: 'surround_tagger_reco', layer: 'window' },
        calorimeter_reco: { cpp: 'calorimeter_reco', layer: 'window' },
        timing_detector_reco: { cpp: 'timing_detector_reco', layer: 'window' },
      } else {}
    ),
  };
  // The output module records the job in the file's provenance: the
  // configuration built here (run_info; it is serialised before this function
  // returns, so modules or resources a caller adds or changes afterwards are
  // not in it), the input, whose own provenance it copies, the geometry
  // database it reconstructed with, and max_windows, since a job that stops
  // there does not correspond to the whole input's PoT.
  workflow + {
    modules+: {
      rec_output+: {
        run_info: std.manifestJsonMinified(workflow),
        input_files: [p.input_file],
        external_files: { geometry: p.db_file },
        [if p.max_windows != null then 'max_windows']: p.max_windows,
        [if p.pot != null then 'pot']: p.pot,
      },
    },
  }
