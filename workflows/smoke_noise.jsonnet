local reconstruction = import 'lib/reconstruction.libsonnet';

// smoke.jsonnet, but on an input with out-of-time noise hits along the
// tracks. scripts/smoke.sh expects its truth check to fail for now.
reconstruction({
  input_file: 'smoke_noise_input.root',
  sim_particles: true,
  db_file: './smoke_geometry.db',
  field: { placements: './smoke_placements.json' },
  rntuple_file: 'smoke_noise_output.root',
  histo_file: 'smoke_noise_validation.root',
})
