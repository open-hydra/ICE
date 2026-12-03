# Case Directory

An ICE case is one directory: a settings file, `input.ini`, and a few data files in `INPUT/`. This page says what each
file holds and how the files are named.

```mermaid
flowchart LR
    ini["input.ini<br/>the settings of the run"]
    phase["INPUT/phase.txt<br/>one line per material:<br/>name, groups, constants"]
    props["INPUT/properties.dat<br/>properties against temperature"]
    ic["INPUT/ic.tec<br/>mesh and initial state"]
    bc["INPUT/bc.txt<br/>boundary conditions"]
    gas["INPUT/gas.tec<br/>gas field (optional)"]
    ice(("ICE"))
    ini --> ice
    phase --> ice
    props --> ice
    ic --> ice
    bc --> ice
    gas -- "present: coupled run" --> ice
```

ATLAS writes every file of `INPUT/` except the gas field, which comes from the gas solver. `input.ini` is written by
hand (or by ATLAS's GUI).

## Layout

ICE runs in the case directory and reads every path relative to it.

```text
my_case/
├── input.ini                  # the settings of the run
├── INPUT/
│   ├── ic.tec                 # the mesh and the initial state
│   ├── bc.txt                 # the boundary conditions (ATLAS BCB)
│   ├── phase.txt              # the materials (ATLAS); optional with one material
│   ├── properties.dat         # the material properties against temperature; optional with one material
│   └── gas.tec                # the gas field; optional, and it switches the coupling on
└── OUTPUT/                    # create it before the run
    ├── field.tec              # the solution, also read by a restart
    ├── residual-history.dat   # the residuals
    └── <probe>.txt            # one file per probe
```

## Three things to know

- **The mesh is inside `ic.tec`**: its first three variables are the node
  coordinates. There is no separate mesh file. (The `MESH/` folder of the shipped
  cases is only where the mesh generator wrote its files.)
- **The gas file decides the coupling.** If `INPUT/gas.tec` exists, ICE reads the gas
  field and exchanges momentum, heat and, if asked, radiation and mass with it; it
  never changes the gas (one-way coupling). If it does not exist, the cloud moves with
  no exchange at all. `gas-path` changes the folder ICE looks in.
- **`OUTPUT/` must exist** before the run. The `ICE.sh` script of the shipped cases
  creates it.

## The files of `INPUT/`

| File | Holds | Needed | Page |
|---|---|---|---|
| `ic.tec` | the mesh and the initial state of every family | always | [Initial Conditions](initial-conditions.md) |
| `bc.txt` | the boundary conditions (`bc<n>.txt` for grid level *n*) | always | [Boundary Conditions](boundary-conditions.md) |
| `phase.txt` | the materials: name, groups, constants | with several materials | [Phase & Material Data](phase.md#the-phase-file) |
| `properties.dat` | the properties of each material against temperature | with several materials | [Phase & Property Files](reference/phase-format.md#the-property-table) |
| `gas.tec` | the gas field | for a coupled run | [Gas Field & Coupling](gas-field.md#standalone-or-coupled) |
| `<gas-phase>-phase.txt` | the gas phase: its species | with combustion, ICE running alone | [Combustion](configure/combustion.md#the-gas-the-burnt-mass-becomes) |

These are the names when the phase has no name: see [Names of the files](#names-of-the-files).

## Names of the files

| Key | Default | Effect |
|---|---|---|
| `phase` | absent: no prefix | every file of the condensed phase is named `<phase>-...` |
| `gas-phase` | absent | the gas phase file of a burning run alone: `INPUT/<gas-phase>-phase.txt` (else `INPUT/phase.txt`) |

ATLAS names the files of a phase by its `name`, so `phase` lets a case keep the names ATLAS wrote. A name cannot
contain `-`. For example:

| | `phase` absent | `phase = part` |
|---|---|---|
| Read from `INPUT/` | `ic.tec`, `bc.txt`, `phase.txt`, `properties.dat` | `part-ic.tec`, `part-bc.txt`, `part-phase.txt`, `part-properties.dat` |
| Written to `OUTPUT/` | `field.tec`, `residual-history.dat` | `part-field.tec`, `part-residual-history.dat` |

`gas.tec` and the probe files keep their names.

**Name the condensed phase** when another phase or solver uses the same names:

- **Combustion, ICE running alone.** The gas phase also has a phase file. Name the condensed phase with `phase`, or the
  gas with `gas-phase`: the run stops if both files are `INPUT/phase.txt`.
- **A gas solver in the same directory.** MOSE also writes `OUTPUT/field.tec` and `OUTPUT/residual-history.dat`: without
  `phase`, each code overwrites the other's files.

The run also stops if the phase file it reads is that of a gas. A coupled hydra run gives each phase its own prefix.
