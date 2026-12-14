# Changelog

All notable changes to ICE are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). An entry that begins with **Breaking.** asks a user to
change an input or a build.

## [Unreleased]

### Changed

- **Breaking.** A symmetry face (`300`) mirrors the dispersed phase always, as `200` and face 3 already did: drops
  moving out through it no longer leave the domain, and a cloud that drifts onto it stays in. A dispersed-phase wall
  (`301`) still lets the drops that move out through it go, and mirrors on face 3. A `300` face meant as an outflow
  for the drops, such as an outer or far-field face, must now be `301`; the Doisneau cases are, on face 1. See
  [Symmetry, Walls & Axisymmetry](docs/user/boundaries/symmetry-walls.md). The fast test `SymmetryOutflow`.
- The side faces of an axisymmetric wedge (`200` on faces 5 and 6) take the neighbouring wedges as ghosts, the cell
  turned about the axis by the wedge angle (the AG tensor as R P R^T), instead of its mirror image. The swirl is still
  not integrated on a wedge, and without it the two are the same ghost: cases move at round-off only. `200` elsewhere
  (the axis, a plane or 3-D mesh) mirrors as before; the set-up names the rule of each face, and warns on a 3-D mesh.
  The unit test `WedgeGhostUnit`.
- The swirl on an axisymmetric wedge is integrated for MK and IG: the azimuthal velocity `w` is no longer set to zero at
  set-up, and the side faces' flux gives its centrifugal and Coriolis terms, as MOSE does for the gas. The time step
  also follows the swirl: its turning rate `|w|/r` and its speed along the resolved directions (`compute_dt`). MK and IG
  cases with swirl in their initial state, or with a gas that swirls, now keep it, and their results change
  (**breaking** for such cases); cases without swirl are unchanged (ICE's axisymmetric tests byte for byte; a coupled
  deck whose gas carries round-off swirl at round-off). An `[INFO]` line says the swirl is integrated. AG keeps its
  swirl frozen on a wedge (`w`, `P13`, `P23` set to zero and not integrated, with a warning that says why): ICE keeps
  the AG tensor realisable only through its diagonal in the frame of the mesh, and a turning AG cloud ended with tensors
  that are not. The fast test `WedgeSwirl`.
- **Breaking.** `200` on the $k$ faces of a 3-D block makes it a periodic sector about the $x$ axis, turned into itself
  (its plane $k = n_k$ the plane $k = 0$ turned, node for node), instead of a mirror with a warning; a 3-D block with
  `200` on part of its $k$ faces, on one of them, or whose $k$ planes are not one turn apart stops the set-up. No ICE
  or hydra test carried `200` on the $k$ faces of a 3-D block. MK and IG are served, their swirl integrated; an AG
  family on a sector stops the set-up, since ICE keeps the AG tensor realisable only through its diagonal in the frame
  of the mesh and the cells of a sector lie at different azimuths (a radial outflow alone stopped). See
  [Symmetry, Walls & Axisymmetry](docs/user/boundaries/symmetry-walls.md#periodic-sectors-3-d). The fast test
  `SectorPeriodic`, the unit test `SectorFillUnit`.

### Fixed

- Drops crossed a symmetry face (`300`, or any face whose ghosts mirror the cell) that is not along x, y or z, MK
  included: the states on its two sides were reconstructed independently, each limited component by component in the
  frame of the mesh, and were mirror images only on faces along the axes. A cloud driven obliquely into a wall turned
  by 30 degrees lost 1.2e-3 of its mass (MK), 5.0e-4 (IG); head-on into a face at 22.5 degrees, 3.8e-2 (MK). The state
  beyond a mirror face is now the mirror image of the state on the cell's side, and only momentum (with AG the tensor)
  crosses it: no mass, energy or number, on any face, curved walls included, face by face. Faces along the axes move at
  round-off. See [Boundaries](docs/theory/numerics/boundaries.md#mirror-faces). The fast test `MirrorTurned`.
- IG and AG on an axisymmetric wedge lost mass through the side faces (`200` on faces 5 and 6) whenever the flow
  moved off the axis: the MUSCL reconstruction across the turned ghosts, component by component in the frame of the
  mesh, gave the two faces of a cell different fluxes, 1.3e-5 of the mass of a ring doubling its radius on a
  1-degree wedge, 5.3e-5 on a 2-degree one. The flux of a side face is now the cell's own state turned into the face,
  as in MOSE: no mass, energy or number crosses the side faces, exactly, and the pressure gives the hoop force. Wedge
  cases at rest or along the axis move at round-off. The fast test `WedgeMass`.

## [2.0.2] - 2026-12-09

### Changed

- Theoretical Guide: Physics and Numerics sections, as in MOSE; a new page on the coupling with the gas.
  See [Theoretical Guide](docs/theory/index.md).
- Coupling Interface: the stage-by-stage step (`Shared_Step_*`).
- `CITATION.cff`: version, abstract and keywords; authors ordered by contribution.

## [2.0.1] - 2026-12-09

### Fixed

- ICE builds on macOS: `sched_getcpu` is used on Linux only (thread groups by socket stay Linux-only;
  `ICE_THREAD_GROUPS` works everywhere).

## [2.0.0] - 2026-12-04

The material input is reorganised: inputs written for 1.x must be updated.

### Added

- `Shared_Step_Begin`, `_Stage`, `_Events`, `_End`: a coupler takes a step stage by stage, with the gas of each stage.
- `ICE_Mod_Step`: a coupler gives ICE and its gas one time step (`next_step`, `give_step`).
- `set_gas_fraction`: a coupler gives each material its vapour, or its oxidiser, cell by cell.
- `solidification` is a key of `[ICE-Physics]`; the set-up prints where each constant comes from.
- Verification case Q, [water drops in a column](docs/vv/verification/water-column.md).

### Changed

- **Breaking.** `[ICE-Physics]` holds the models only; the constants go in `[ICE-Phase]`, `[ICE-Evaporation]`,
  `[ICE-Combustion]`, `[ICE-Solidification]`. See [Material Constants](docs/user/configure/constants.md).
- **Breaking.** The phase file holds constants only, and `models.txt` is no longer read.
- **Breaking.** `input.ini` wins over the phase file, with a warning; `-` leaves a value to the file.
- **Breaking.** Constants have no default: one an active model needs stops the run when missing;
  `evaporation-coefficient` is now `alpha-e`, and `combustion = direct` needs `T-burn`.
- **Breaking.** `emissivity`, `k-liq`, `mu-liq`, `vapour-specific-heat` of `input.ini` replace their columns.
- **Breaking.** `vapour-mass-fraction` and `X-eff` are removed: the gas gives them (ICE alone: dry gas, X = 1).
- **Breaking.** Files have no `part-` prefix by default; `phase = part` keeps it.
- Evaporation measures mass fractions against the gas without its vapour: none into a saturated gas.
- A material's model holds for all its groups.
- The User Guide follows MOSE's.

### Fixed

- Burn-out with ifx and OpenMP: some burnt-out cells were not emptied.

## [1.2.0] - 2026-11-30

### Added

- Inlets `411` and `413`: a `401` and `403` with an acceleration length `delta` instead of `kV`.
  See [Inlets](docs/user/boundaries/inlets-extrapolation.md#acceleration-length).

### Fixed

- `tau-factor` bounds the first step of a run and of each grid level too.

## [1.1.0] - 2026-11-24

### Added

- `combustion = Beckstead`, the d^n law, as in IGLOO.
- Burn-out: a burning material without `d-stop` burns out; the removed mass goes to the coupler (`take_removed`).
- Generated mass: the oxide of a burning material is born in another family (`set_generation`, `d-gen`).
- The coupling interface `ICE_Mod_Exchange`: gas state, exchange rates, births, absorption and removal.
  See [Coupling Interface](docs/development/coupling.md).
- Steady coupled runs: step bounds for burning cells and for the empty cells a source fills.
- `ICE_gas_by_coupler`: a coupler that owns the gas sets it.

### Changed

- **Breaking.** `d-res` is renamed `d-stop`.
- **Breaking.** The constants of the burning models move to the models file; `q-comb` is required there.
- **Breaking.** `q-comb`, `d-stop`, `d-burnout` are no longer keys of `[ICE-Physics]`.
- **Breaking.** `combustion = direct` without `T-burn` stops when `boiling-pressure` is not one atmosphere.
- **Breaking.** The burning models are named `COMB_BECKSTEAD` = 1 and `COMB_DIRECT` = 2, as in IGLOO.
- `combustion = direct` burns at `T-burn` down to `d-stop`, each material checked on its own.
- A breakup model is ignored with a warning (IGLOO has one, ICE does not).
- Two-way coupled with RK2 or RK3: the gas receives the step's weighted rates, not the last stage's.

## [1.0.0] - 2026-11-11

The first stable release: from 1.0.0 a change to an input or a build comes with a new major version.

### Added

- `combustion = direct` (Gallier and Godfroy 2009).
- Drop internal heating (`liquid-conduction = P2T`) and boiling (`boiling = ZGR`), as in IGLOO.
- `boiling-pressure`; an `Emissivity` column and a temperature-dependent liquid cp in the property table.
- The banner prints the compiler options; CI also tests with TecIO; `install.sh build --update-deps`.
- Documentation built with Zensical, rewritten; V&V grouped by subject.

### Changed

- **Breaking.** An evaporating material must give its vapour data; the run names what is missing.
- **Breaking.** ORION 2.2 or a later 2.x is required, checked out by the configure in `lib/ORION`.
- **Breaking.** `ORION_PATH`, `FINER_PATH` and `install.sh update --remote` are removed:
  use `FETCHCONTENT_SOURCE_DIR_ORION` and `_FINER`.
- FiNeR v2.3.0 moves to `lib/FiNeR` (delete `lib/third_party`).
- A negative density after the update is counted and warned.
- Near-empty IG/AG cells have their dispersion capped.
- The property table is read by ORION's Tecplot reader (BLOCK packing works too).

### Fixed

- MUSCL face values stay between the two cells on cells of different lengths.
- Probes accept the pressure names of the solution files.
- A build without TecIO refuses `tecplot binary` at set-up.
- Warnings for forward Euler with MUSCL above its CFL bound, and for an under-resolved ZGR step.

## [0.1.0-alpha] - 2026-11-04

First public release. See the [README](README.md) for the features.

### Added

- MK, IG and AG closures; drag, convective heat, radiation, evaporation and solidification.
- Multi-block grids with connections and chimera overset; MPI over blocks, OpenMP with thread groups.
- Materials and inlets from ATLAS's phase files, including the 401 mixture inlet over several families.
- Restart that resumes the counters, and residual history per family.
- Tecplot (ASCII and binary) and VTK output; point probes.

[Unreleased]: https://github.com/open-hydra/ICE/compare/v2.0.2...HEAD
[2.0.2]: https://github.com/open-hydra/ICE/compare/v2.0.1...v2.0.2
[2.0.1]: https://github.com/open-hydra/ICE/compare/v2.0.0...v2.0.1
[2.0.0]: https://github.com/open-hydra/ICE/compare/v1.2.0...v2.0.0
[1.2.0]: https://github.com/open-hydra/ICE/compare/v1.1.0...v1.2.0
[1.1.0]: https://github.com/open-hydra/ICE/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/open-hydra/ICE/compare/v0.1.0-alpha...v1.0.0
[0.1.0-alpha]: https://github.com/open-hydra/ICE/releases/tag/v0.1.0-alpha
