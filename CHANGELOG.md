# Changelog

All notable changes to ICE are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). An entry that begins with **Breaking.** asks a user to
change an input or a build.

## [Unreleased]

### Added

- Boundary codes `105` and `106` (cut-overlap) and the cut file `INPUT/<prefix>cut.txt` that ATLAS writes beside the BC
  file are read and checked against the mesh and the BC file (`ICE_IO_Cut`): the format version, every index, every
  cell in a cut block, the closure of every cut cell (1e-9 of its size squared, the size ATLAS measures it in), its
  open volume, the groups of small cut cells and the volume of their active members, the listed faces (every face
  between a retired cell and an active or cut one listed, closed), the donors of the ghost cells and of the retired
  cells (none of them retired, nor a ghost cell of a cut or retired cell: chained pairs); the volumes and faces of the
  cut cells are replaced by those of their open part. A file that does not fit stops the setup, naming the file, the
  line or the record, and the cell; so do more than one grid level or MPI rank, a BC file holding both chimera
  (`102`) and cut-overlap records, and a mesh holding a periodic sector (`200` on the k faces of a 3-D block). The
  unit test `CutReaderUnit`, rows of the `Refusals` test (the one of more than one rank in `RefusalsMPI`, registered
  with an MPI build only), and stored pairs in `test/Cut` written by `make_pairs.py`
  (`write_cut_pair` in `test/verification/common.py`). The `BCmix` line of the timers names `105` and `106`.
- Such a mesh is solved at first order: one flux per piece between the owner's cell and the cut cell, the retired
  cells filled from the owner and never updated, the ghosts that read them filled again after them, one residual, step
  and state per group, the step of a cut cell on its open geometry (its open faces and its pieces), an empty one's
  that a source fills too. The solution ends with `cut_class`, which a restart ignores. `ICE_Mod_Exchange` gains
  `cut_class`, `holder_of`, `cell_volume` and `fold_groups`: a group's exchange is read at its holder per unit volume
  of the group, and a birth, absorption or removal at a retired cell or at a group's other cell stops ICE. The step a
  coupler asks for (`next_step`) is bounded by the relaxation of the cells that exchange (`tau-factor`): the retired
  cells and a group's other cell, which take no exchange of their own, are left out (the unit test `StepUnit`).
  `irs = true` (implicit residual smoothing) on such a mesh stops the setup, and a reading of `input.ini` during the
  run that sets it stops ICE at the next step; so do a connection or periodic record (`101`, `201`) whose cell is
  retired on either side or on both, or whose face the cut file lists (the cut region of
  a cut block may not reach a connection or periodic face of that block in this version), a `106` record on a cell
  neither cut nor retired, and a BC file with one copy per family whose copies do not hold family 1's `105` and `106`
  records. A density floored after an update on such a mesh adds a line after the floor's count, at the shell
  cadence and at the end: the most negative density before the floor, its cell, and the mass the floor added.
  The verification case `CutOverlap` (free stream and conservation across the cut with the MK, IG and AG
  closures, stage by stage too, no density floored with MK and IG, the mass of two clouds colliding on the pair
  closed, a steady run, a one-way drag relaxation, two families through the cut, the floor's line), the unit test
  `CutExchangeUnit` (the exchange, the step of cut cells against their whole cells' on a 2-D and a wedge pair, an
  empty one's on the wedge too, and the coupled paths: sources, step bounds, a steady burn-out that takes a group as
  one cell, generated mass and births),
  the legs `Equiv3DCutThreads`, `Equiv3DCutGroups`, the `cut-box`, `cut-side` legs of `RestartExact` and the `cut-irs`
  leg of `IniError`.
- Such a mesh is solved at second order too (`space-reconstruction = MUSCL`): next to the cut, the cells of the cut
  block take their state at a face or a piece from a weighted least-squares gradient of their group or cell (at an
  edge or a corner of mirror faces over the images of the cells across them too), limited by Barth and Jespersen at
  the centroids of their open faces and pieces, the density kept in [0, 2 rho]; the ghost of a mirror or extrapolation
  face, or of an inlet of no mass flux, at its cell's image across the face, that of any other inlet on the face; at a
  wall or inlet face whose ghost copies the cell, and at an extrapolation face, both sides of the face take that state;
  the owner's cell takes its state at a piece from its own MUSCL slopes through its metric; at a mirror face only the
  momentum (with AG the tensor) crosses, as at any mirror face. A state there that the
  closure refuses (a negative density or pressure) has its slopes halved until it is accepted, as at any face; no other
  bound applies (a bound on the owner's density gradient at its pieces and a rule that gives an empty side no velocity
  were measured and not taken). The positions are the cut file's and the 24-tetrahedron centroid of every other cell (`cell_centroid24`,
  `ICE_Mod_Metrics`, which also makes `compute_metrics` public). The unit test `CentroidUnit`, the verification case
  `CutSymmetry`, the verification case `CutSecondOrderCloud` (a cloud translated across the cut at second order, its
  error at most 1.02 of the cut block's alone and below the first order's ratio), the verification case
  `CutCollision` (two clouds colliding on the pair at second order, the pair closed: its mass kept to 9e-14, no
  velocity above the clouds'), the legs `Equiv3DCutThreadsMUSCL`,
  `Equiv3DCutGroupsMUSCL` and `cut-box-muscl` of `RestartExact`, and accept rows of `Refusals` that solve the stored
  pairs with MUSCL.

## [3.0.0] - 2026-12-14

Boundary codes `300` and `200` change meaning: check the faces of existing decks.

### Changed

- **Breaking.** `300` always reflects the drops; a face meant as an outflow for them must be `301`.
  See [Symmetry, Walls & Axisymmetry](docs/user/boundaries/symmetry-walls.md).
- **Breaking.** `200` on the k faces of a 3-D block is a periodic sector, no longer a mirror.
  AG families, and sectors split in several blocks around the axis, stop the set-up.
- Wedge side faces (`200`) take the neighbouring wedge, the cell turned, as ghost.
- MK and IG integrate the swirl on a wedge, and the time step follows it; AG keeps it at zero.

### Fixed

- Drops no longer cross a mirror face that is not aligned with x, y or z.
- IG and AG no longer lose mass through the side faces of a wedge.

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
