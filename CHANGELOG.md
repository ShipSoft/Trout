# Changelog

All notable changes to this project will be documented in this file.

## [0.5.0] - 2026-12-29

### Features

- Record job provenance in the reconstruction output
- *(tracking)* Count what the tracking drops and report it once

### Bug fixes

- Don't fall back to the working directory for a missing geometry DB
- *(io)* Only make time windows where there are hits
- *(workflows)* Read Shannon's default output file name
- Make install-hooks work with prek 0.6
- Check the hooks path and drop old hook registrations
- Require prek 0.6.1, the first with uninstall --scope
- *(pixi)* Diff clang-tidy-diff against the merge base
- *(io)* Record the geometry and PoT the job really used
- *(io)* Warn when the PoT is left out because the job reached max_windows
- Keep the provenance record on negative seeds, forward pot, skip failed setups
- Store measurement positions in global coordinates
- Let clang-tidy and gcovr count the CPUs
- Follow the tracker stations of shipgeometry 0.4
- *(driver)* List the job as a layer so folds over the job finish

### Refactor

- [**breaking**] Read hits in sliding time windows
- [**breaking**] Register the tracking geometry and field as phlex resources
- *(field)* Load the field map with explicit directories
- Apply clang-tidy's mechanical fixes
- Name the seed time cut range check
- Build the tracking geometry with ACTS's GeoModel plugin
- *(tracking)* Seed and check candidates in free functions

### Documentation

- Link documentation site from README
- Add a Codecov badge to the README
- Spell the project Trout in CITATION.cff

### Styling

- *(seeding)* Clang-format the every-pair oracle

### Testing

- Compare smoke-test tracks in global coordinates
- *(tracking)* Hand each seeding and candidate test a Checker
- *(seeding)* Compare the range search's pairs with every-pair search
- *(seeding)* Move the every-pair oracle into its own function
- *(smoke)* Require one tracking report per job and check that its totals add up

### Miscellaneous

- Update pixi lock file
- Measure test coverage and upload it to Codecov
- Pick the coverage build directory from the pixi environment
- Move pixi lock updates to Renovate
- Run the unit tests
- Check C++ with clang-tidy
- Check the aggregator jobs with check-jobs
- Test against the split geometry service packages

### Build

- Drop the expat workaround
- Take Geant4 from shipgeometryservice
- Require data-model 0.7
- Cap shipgeometryservice below 0.7
- Cap phlex below 0.5
- Require shipgeometry 0.4, which publishes the tracker stations
- Lock the published geometry and ACTS plugin packages
- Drop the geometry service dependency

## [0.4.0] - 2026-11-27

### Features

- Take the spectrometer field from a placement manifest

### Bug fixes

- Reject translation alongside placements
- Use ROOT::RFile with ROOT 6.42
- Keep linked libraries on macOS without --no-as-needed

### Refactor

- *(tracking)* Give fit_seed the spill context as its own input

### Documentation

- *(io)* Drop the selector lvalue-move note

### Performance

- *(tracking)* Let generate_seeds run spills concurrently

### Miscellaneous

- Build and test on linux-aarch64
- Open automated PRs as ship's mate
- Sync shared configs
- Update pixi lock file

### Build

- Move to shipgeometry 0.3.0
- Require ACTS 48
- Lock field-service 0.5.0 and ship-field-maps 0.1.0
- Cap field-service at <0.6 to match CMake requirement
- Relock libjsonnet from conda-forge
- Look up Boost without the json component
- Depend on expat until shipgeometryservice does
- Move to field-service 0.6
- Lock ROOT 6.42
## [0.3.1] - 2026-10-20

### Build

- Move to geometry_service 0.6
## [0.3.0] - 2026-10-19

### Refactor

- [**breaking**] Move Trout into SHiP::trout and onto data-model 0.6

### Miscellaneous

- Add advisory builds against ShipSoft library mains

### Build

- Resolve SHiP packages from ship-experiment/stable
- Keep ship-random below 0.3
- Move to ship-random 0.3
- Move to ship-random 0.4
## [0.2.0] - 2026-10-14

### Features

- [**breaking**] Require phlex 0.4.1
- [**breaking**] Load field maps in the SHiP field-map format

### Bug fixes

- *(release)* Tag the release only after it lands on main
- *(tracking)* Measure both local coordinates of a station hit
- *(geometry)* Let tracks leave the station volume

### Refactor

- Take PhiloxRng from ship-random
- Use field_service's ACTS adapter and placement helpers

### Documentation

- *(tracking)* Note that phlex 0.4.1 lifts the unfold workarounds

### Testing

- *(smoke)* Require every generated track to be reconstructed
- *(smoke)* Count repeated hits and duplicate tracks in truth check

### Miscellaneous

- *(lint)* Move gersemi to 0.29.1
- Sync shared configs
- Update pixi lock file
- Update pixi lock file

### Build

- *(pixi)* Keep shipdatamodel out of the base dependencies
- Keep shipdatamodel below 0.6
## [0.1.0] - 2026-09-21

### Features

- Spectrometer tracking
- Spectrometer tracking
- Spectrometer tracking
- Add all detectors
- Reconstruction
- Reconstruction
- Reconstruction
- Reconstruction
- Reconstruction
- Trout. Assisted by claude sonnet 5

### Bug fixes

- *(build)* Install all reconstruction plugins, enable warnings
- *(geometry)* Make container bounds unit-consistent, search stations in one pass
- *(field)* Fail anomalous field lookups instead of silently returning zero
- *(field)* Catch non-standard exceptions from the field evaluator
- *(smoke)* Generate findable tracks and all smoke inputs in-tree
- *(smoke)* Point the smoke workflow at the inputs it generates
- *(smoke)* Load the field map from the working directory
- *(smoke)* Reject event counts with trailing characters
- *(pixi)* Keep the committed lock resolvable without a sibling checkout
- *(release)* Match the CMake project() version declaration

### Refactor

- Remove dead code and tighten namespace hygiene
- *(workflows)* Factor shared jsonnet body, fix field-map typo
- Deduplicate the placeholder per-subdetector modules

### Documentation

- Describe the actual project and toolchain

### Performance

- Share the digitised hit collections between consumers

### Styling

- End README.md with a newline

### Miscellaneous

- *(licensing)* Trim vendored ACTS headers and label them MPL-2.0
- Adopt the standard SHiP workflow set
- Spell out the token scopes each caller needs
- Gate merges on uniform aggregator checks

### Build

- *(pixi)* Make the default environment self-sufficient, add lint env
