local reconstruction = import 'lib/reconstruction.libsonnet';

// Events far apart, as late radioactive decays leave them. Only stretches of
// time with hits get a window, or the job would need billions of them.
reconstruction({
  input_file: 'smoke_sparse_input.root',
  sim_particles: true,
  db_file: './smoke_geometry.db',
  field: { file: './smoke_field.root', map: 'smoke_field' },
  rntuple_file: 'smoke_sparse_output.root',
  histo_file: 'smoke_sparse_validation.root',
})
