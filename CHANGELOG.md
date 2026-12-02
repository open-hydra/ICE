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
  line or the record, and the cell; so do more than one grid level or MPI rank, and a BC file holding both chimera
  (`102`) and cut-overlap records. The unit test `CutReaderUnit`, rows of the `Refusals` test, and stored pairs in
  `test/Cut` written by `make_pairs.py`
  (`write_cut_pair` in `test/verification/common.py`). The `BCmix` line of the timers names `105` and `106`.
- Such a mesh is solved at first order: one flux per piece between the owner's cell and the cut cell, the retired
  cells filled from the owner and never updated, the ghosts that read them filled again after them, one residual, step
  and state per group, the step of a cut cell on its open geometry (its open faces and its pieces), an empty one's
  that a source fills too. The solution ends with `cut_class`, which a restart ignores. `ICE_Mod_Exchange` gains
  `cut_class`, `holder_of`, `cell_volume` and `fold_groups`: a group's exchange is read at its holder per unit volume
  of the group, and a birth, absorption or removal at a retired cell or at a group's other cell stops ICE.
  `space-reconstruction = MUSCL` on such a mesh stops the setup; so do `irs = true` (implicit residual smoothing),
  which a reading of `input.ini` during the run that sets it stops at the next step, a connection or periodic record
  (`101`, `201`) whose cell is retired on either side or on both, or whose face the cut file lists (the cut region of
  a cut block may not reach a connection or periodic face of that block in this version), a `106` record on a cell
  neither cut nor retired, and a BC file with one copy per family whose copies do not hold family 1's `105` and `106`
  records. The verification case `CutOverlap` (free stream and conservation across the cut with the MK, IG and AG
  closures, no density floored, a steady run, a one-way drag relaxation, two families through the cut), the unit test
  `CutExchangeUnit` (the exchange, the step of cut cells against their whole cells' on a 2-D and a wedge pair, and the
  coupled paths: sources, step bounds, a steady burn-out that takes a group as one cell, generated mass and births),
  the legs `Equiv3DCutThreads`, `Equiv3DCutGroups`, the `cut-box`, `cut-side` legs of `RestartExact` and the `cut-irs`
  leg of `IniError`.
- Inlet codes `411` and `413`: a `401` and a `403` whose field 2 is an acceleration length `delta` [m] instead of `kV`.
  The speed ratio is the one a particle released at rest reaches over `delta` under the run's drag law in the gas of
  the cell, computed at every ghost fill (`ICE_Lib_Injection`); the `411` density divides by it, so the mass flux is
  that of the `401`. A `delta` that is not positive and finite, or `drag = NoDrag` with a mass flux, stops the setup.
- Drop internal heating and boiling, as in IGLOO: `liquid-conduction = P2T` (parabolic temperature profile) and
  `boiling = ZGR` (Zuo-Gomes-Rutland), with `k-liq` and `mu-liq`.
- `boiling-pressure`: the pressure at which `boiling-temperature` is given (default one atmosphere).
- The property table takes an `Emissivity` column by material, and a liquid cp that varies with temperature.
- The banner prints the compiler options of the build.
- CI builds and tests with TecIO (`USE_TECIO=ON`) too.
- `install.sh build --update-deps` selects the newest ORION 2.x again; a [Versioning](docs/development/versioning.md)
  page.
- The documentation is built with Zensical (strict in CI), with a new home page, and its pages were rewritten to
  read more easily; the Overview moved into Getting Started.
- The Code Verification page is split into five topic pages, and the V&V section is grouped by subject.
- `combustion = direct` (Gallier and Godfroy 2009), in `[ICE-Physics]` or as the material's token: drops burn at
  `T-burn` (else `boiling-temperature`) down to `d-stop`, `q-comb` going to the gas; one gas species. Each burning
  material is checked on its own. Its latent heat is the `Lv` column of the property table at the burning
  temperature, else `latent-heat`.
- `combustion = Beckstead`, the d^n law (`K-burn`, `n-burn`, `X-eff`, `beta-part`, `T-ign`), as IGLOO's.
- The constants of a burning model are rows of `INPUT/<prefix>models.txt` (written by ATLAS GPB), one per material
  and kind: `<material> combustion <model> key=value ...`; the row gives `q-comb` (`q-comb=0` allowed).
- A burning material without `d-stop` burns out. Time-accurate, in a run with a gas, the burning drops of a cell at
  or below `d-burnout` (else a drop mass of 1e-20 kg), or whose step burns what is left, leave the cell empty (its
  velocity kept); their mass, momentum and energy are kept as an amount that a coupler takes (`take_removed`) and
  hands to its gas.
  Steady, a burning cell's exit burns a fraction of what leaves it, rising from 0 at the removal size to all of it
  at 0.90 times it (`burnout_band`, printed by the setup). A drop that does not burn is not removed.
- The generated mass of a burning material: a coupler that declares the material its condensed oxide is born as
  (`set_generation`, with the kg generated per kg burnt) gets it born in that material's family, with the burning
  drops' velocity and temperature, each drop at `d-gen` (a constant of the row). The births are the step's rates,
  weighted over the stages as the update weighs them, and the gas does not receive them: time-accurate, the step
  times them is added after every family's step; steady, they are the births in force on the generation family over
  its next step. ICE alone generates no mass.
- The coupling interface, `ICE_Mod_Exchange` (a [Coupling Interface](docs/development/coupling.md) page): the gas
  state a coupler sets (`set_gas`); what a family gives the gas over its last step (`exchange_rate`) and what its
  burn-out removed (`take_removed`), each as the gas's mass, momentum and energy, the generated mass and the heat of
  reaction; where mass is born (`set_generation`, `birth_family`); births from any solver, at once (`add_birth`) or
  as rates in force (`add_birth_rate`, `clear_import_rates`), each a packet of mass, momentum, energy and number
  (`birth_packet`). ICE's own generated mass is born through the same calls.
- Absorption and removal for a coupler (`ICE_Mod_Exchange`): `add_absorption_rate` puts a mass into the drops of a
  cell without adding drops (`absorption_packet`; the `IG` and `AG` velocity moments included);
  `add_removal_rate` takes a mass out of a cell as whole drops at its state and returns what left. Both are rates in
  force until `clear_import_rates`, as births are, and a cell a removal empties steps no further than empties it.
- Steady coupled runs: a burning cell steps at most half its bulk density over its burn. The empty cells a source
  fills or a burning family empties step no further than what fills them (time-accurate: the global step at most
  the source's).
- `ICE_gas_by_coupler` (`ICE_Global_m`): a coupler that owns the gas phase sets it, and `gas-phase` is then refused.

### Changed

- **Breaking.** `d-res` is renamed `d-stop`. A models-file row with `d-res` stops naming `d-stop`; in
  `[ICE-Physics]` it is a key ICE does not know, which stops the run.
- **Breaking.** The constants of the burning models leave the material line for the models file: a constant on the
  line stops and names the file, and the line's real keys are `alpha-e`, `k-liq`, `mu-liq`, `T-melt`, `h-fus`,
  `T-nuc` and `cp-solid`. A carried material (`carry=` on the line, a carry row, a material of 0 groups) stops: ICE
  does not model it.
- A breakup model (`breakup=` on the material line, a `breakup` row of the models file) is ignored with a warning:
  ICE has no breakup model (IGLOO has). It stopped the run before, as an unknown key or kind.
- **Breaking.** `q-comb`, `d-stop` and `d-burnout` are no longer keys of `[ICE-Physics]`: there they stop the run,
  naming the models file. A burning material's row must give `q-comb`.
- **Breaking.** `combustion = direct` without `T-burn` stops when `boiling-pressure` is not one atmosphere: the
  burning temperature `boiling-temperature` stands for is the one at 101325 Pa.
- **Breaking.** The burning models are named `COMB_BECKSTEAD` = 1 and `COMB_DIRECT` = 2 (`ICE_Config_Types_m`),
  IGLOO's numbering: a coupler that read `combSelect` = 1 as `direct` reads the names.
- **Breaking.** An evaporating material must give its vapour data (latent heat, vapour molar mass and cp, boiling
  temperature, ...): the run stops naming what is missing, instead of using aluminium's values.
- A negative density after the update, floored silently before, is now counted and warned.
- Near-empty IG/AG cells have their dispersion capped, so an empty domain fills without diverging.
- Two-way coupled with RK2 or RK3: after a step, `source` and `heat` hold the step's rates, the stages' weighted as
  the update weighs them, instead of the last stage's, so that the gas receives what the phase exchanged. Euler, and
  every run that is not two-way coupled, are unchanged.
- **Breaking.** ORION 2.2 or a later 2.x is required, in place of the submodule `lib/ORION`. The configure checks it
  out in `lib/ORION`. Results are unchanged.
- **Breaking.** `ORION_PATH` and `FINER_PATH` are removed: use `FETCHCONTENT_SOURCE_DIR_ORION` and
  `FETCHCONTENT_SOURCE_DIR_FINER` (`install.sh --include-*` as before). `install.sh update --remote` is removed.
- FiNeR (v2.3.0) moves to `lib/FiNeR`; delete an old `lib/third_party`. Its dependencies follow their default
  branches (`ICE_FINER_DEPS=BACKUP` for fixed releases).
- The property table is read by ORION's Tecplot reader: BLOCK packing works too, and ORION's message says why a
  file cannot be read.

### Fixed

- MUSCL face values stay between the two cells of the face on cells of different lengths (as in MOSE): before, a
  longer cell could overshoot its neighbour.
- The `tau-factor` ceiling acts from the first step of a run and of each grid level: there the drops' relaxation
  time is evaluated at the initial state (one a coupler restored from a restart is kept). Before, that step was
  bounded by `dt-max` and the CFL condition alone, and could overshoot the relaxation.
- Probes accept the pressure names of the solution files, and as many names as the key holds.
- A build without TecIO refuses `tecplot binary` at set-up, not at the first read or write.
- Warnings: forward Euler with MUSCL above its limiter's CFL bound, and a ZGR step that removes over half a cell's
  drop mass.

## [0.1.0-alpha] - 2026-11-04

First public release. See the [README](README.md) for the features.

### Added

- MK, IG and AG closures; drag, convective heat, radiation, evaporation and solidification.
- Multi-block grids with connections and chimera overset; MPI over blocks, OpenMP with thread groups.
- Materials and inlets from ATLAS's phase files, including the 401 mixture inlet over several families.
- Restart that resumes the counters, and residual history per family.
- Tecplot (ASCII and binary) and VTK output; point probes.

[Unreleased]: https://github.com/open-hydra/ICE/compare/v0.1.0-alpha...HEAD
[0.1.0-alpha]: https://github.com/open-hydra/ICE/releases/tag/v0.1.0-alpha
