local reconstruction = import 'lib/reconstruction.libsonnet';

// smoke.jsonnet, but stopping after the first time window and with a geometry
// database that is only found under $SHIPGEOMETRY_ROOT. scripts/smoke.sh checks
// that the provenance names that database and leaves the PoT unset.
reconstruction({
  input_file: 'smoke_input.root',
  max_windows: 1,
  db_file: 'smoke_installed_geometry.db',
  field: { placements: './smoke_placements.json' },
  rntuple_file: 'smoke_limited_output.root',
})
