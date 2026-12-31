# Changelog

All notable changes to ICE are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). An entry that begins with **Breaking.** asks a user to
change an input or a build.

## [Unreleased]

### Changed

- A run that cannot write its solution three times in a row (a full disk, a quota, a permission) stops with an error, every
  MPI rank together, and the message `3 solution outputs in a row were not written`: it went on to its end, and could
  compute for days and save nothing. One or two failed outputs are a warning, as before, and one that is written starts
  the count again. The diagnostic file does not count.
  See [Output & Probes](docs/user/configure/output.md#when-the-disk-is-full).
- A C compiler is required, as ORION requires one: `-DICE_CYCLES=OFF` only leaves out the core-cycle counter.

### Fixed

- A row of `residual-history.dat` or of a probe file that cannot be written (a full disk, a quota) is lost with a warning,
  the file keeps whole rows only and the run goes on; the number of the rows lost is printed when a row is written again
  and at the end. Built with ifx the run stopped; built with gfortran nothing was said, and the file could be left with
  NUL characters in place of rows.

## [3.2.0] - 2026-12-28

### Added

- `[ICE-IO] atomic-output` (`true`, `nosync`, `false`; default `true`): a solution or diagnostic file replaces the
  previous one only when it is complete, written under a temporary name (`field.part.tec`), forced to the disk and
  renamed over it; `nosync` does not force it, `false` writes in place. VTK block files go in two sets in turn,
  `<block>.vts` and `<block>.b.vts`. A program that runs ICE gives its own value through `ICE_atomic_default`
  (`ICE_Config_Types_m`), taken when input.ini does not set the key.
  See [Output & Probes](docs/user/configure/output.md#how-a-file-is-replaced).
- The temporary files that a killed run left are removed at the set-up and at the normal end of a run.

### Changed

- A solution or diagnostic file that cannot be written no longer stops the run: ICE prints
  `[WARNING] <file> was not written (status N)`, keeps the previous file and goes on.
- ORION is required from release 2.3.0 on, whose writers replace a file only with a complete one (`Lib_AtomicFile`).

## [3.1.0] - 2026-12-25

### Added

- `ICE%setup` takes an optional `owner(:)`, the rank of every block, from a host program that partitions the blocks
  itself (hydra-MI2: MOSE's partition). ICE's thread groups and halo follow it; a map that does not give each block a
  rank of the run stops every rank. Without it, ICE partitions as before. See
  [Coupling Interface](docs/development/coupling.md#set-up).

## [3.0.1] - 2026-12-16

### Fixed

- `drag = Henderson` above Mach 1: the term `-1/S^4` of the supersonic fit is inside the bracket multiplied by
  `1.86 sqrt(Ma/Re)`, as the correlation is published. Outside it, C_d was low by up to 21.5 % at Mach 1.75 in dense
  flow (29 % with gamma 1.2) and high by up to 9 % in rarefied flow; the bridge between Mach 1 and 1.75 carried the
  error. See [Drag](docs/theory/physics/exchange/drag.md).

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

[Unreleased]: https://github.com/open-hydra/ICE/compare/v3.2.0...HEAD
[3.2.0]: https://github.com/open-hydra/ICE/compare/v3.1.0...v3.2.0
[3.1.0]: https://github.com/open-hydra/ICE/compare/v3.0.1...v3.1.0
[3.0.1]: https://github.com/open-hydra/ICE/compare/v3.0.0...v3.0.1
[3.0.0]: https://github.com/open-hydra/ICE/compare/v2.0.2...v3.0.0
[2.0.2]: https://github.com/open-hydra/ICE/compare/v2.0.1...v2.0.2
[2.0.1]: https://github.com/open-hydra/ICE/compare/v2.0.0...v2.0.1
[2.0.0]: https://github.com/open-hydra/ICE/compare/v1.2.0...v2.0.0
[1.2.0]: https://github.com/open-hydra/ICE/compare/v1.1.0...v1.2.0
[1.1.0]: https://github.com/open-hydra/ICE/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/open-hydra/ICE/compare/v0.1.0-alpha...v1.0.0
[0.1.0-alpha]: https://github.com/open-hydra/ICE/releases/tag/v0.1.0-alpha
