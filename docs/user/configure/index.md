# Configure

ICE is configured with one file, `input.ini`, in the case directory. This page answers **"how do I switch X on?"**:
find your goal in the table, copy the key, and follow the link for the rules that go with it. New to the file? Start
with [Input File Basics](../input.md).

## Find your switch

### Run control

| To get | Set | In | Page |
|---|---|---|---|
| **A coupled run** (the drops feel the gas) | the gas field `INPUT/gas.tec` | the case folder | [Gas Field & Coupling](../gas-field.md#standalone-or-coupled) |
| **A steady run** (only the converged field matters) | `time-accurate = false` | `[ICE-Numerics]` | [Numerics](numerics.md#time-accurate-or-steady) |
| **A restart** | `newrun = false` | `[ICE-Parameters]` | [Restart](../restart.md) |
| **Settings read again during the run** | `ini-diter` | `[ICE-IO]` | [Runtime Changes](runtime-changes.md) |
| **A time or iteration limit, or convergence** | `time-threshold`, `iter-threshold`, `res-threshold` | `[ICE-Parameters]` | [Run Control](run-control.md#when-the-run-stops) |

### Families and materials

| To get | Set | In | Page |
|---|---|---|---|
| **A family of drops** and its closure (MK, IG, AG) | `closure = ...` | `[ICE-FamilyN]` | [Families & Closures](families.md) |
| **Several materials** | one line per material | `phase.txt` | [Phase & Material Data](../phase.md#the-phase-file) |
| **Properties against temperature** | a zone per material | `properties.dat` | [Phase & Property Files](../reference/phase-format.md#the-property-table) |
| **A name for the files of the phase** | `phase = <name>` | `[ICE-Parameters]` | [Case Directory](../case-directory.md#names-of-the-files) |
| **Different models in one substance** | one line of the phase file per set of groups | `phase.txt` | [Physical Models](models.md#different-models-in-one-substance) |

### Physical models

| To get | Set | In | Page |
|---|---|---|---|
| **Drag**, **convective heat** | `drag`, `heat-transfer` | `[ICE-Physics]` | [Drag, Heat & Radiation](drag-heat.md#drag-and-heat-transfer) |
| **Radiation** | `emissivity` > 0 | `[ICE-Phase]`, the phase file or the table | [Drag, Heat & Radiation](drag-heat.md#radiation) |
| **Evaporation** | `evaporation = <model>` and its constants | `[ICE-Physics]`; `[ICE-Phase]` and `[ICE-Evaporation]`, or the phase file | [Evaporation & Boiling](evaporation.md#evaporation) |
| **Conduction inside the drop**, **boiling** | `liquid-conduction`, `boiling` | `[ICE-Physics]` | [Evaporation & Boiling](evaporation.md#conduction-and-boiling) |
| **Solidification** | `solidification = on` and its constants | `[ICE-Physics]`; `[ICE-Solidification]`, or the phase file | [Solidification](solidification.md) |
| **Combustion** | `combustion = direct` or `Beckstead` and its constants | `[ICE-Physics]`; `[ICE-Combustion]`, or the phase file | [Combustion](combustion.md) |

### Numerics

| To get | Set | In | Page |
|---|---|---|---|
| **Second order in space** | `space-reconstruction = MUSCL`, a `flux-limiter` | `[ICE-Numerics]` | [Numerics](numerics.md#reconstruction) |
| **Grid sequencing** | `levels = 2` (or more) | `[ICE-Multigrid]` | [Grid Levels](../advanced/grid-levels.md) |
| **Residual smoothing** (steady runs) | `irs = true` | `[ICE-Numerics]` | [Residual Smoothing](../advanced/residual-smoothing.md) |
| **Another time step** | `cfl`, `dt-max`, `tau-factor` | `[ICE-Numerics]` | [Time Step](../advanced/time-step.md) |

### Output

| To get | Set | In | Page |
|---|---|---|---|
| **Probes** | `probe1 = <name>` and a `[<name>]` section | `[ICE-Probes]` | [Output & Probes](output.md#probes) |
| **The solution during the run** | `sol-diter` or `sol-dtime` | `[ICE-IO]` | [Output & Probes](output.md#formats-and-frequencies) |

## How `input.ini` is organised

| Section | Contents | Page |
|---|---|---|
| `[ICE-Parameters]` | Restart, when to stop, the names of the phase files | [Run Control](run-control.md), [Case Directory](../case-directory.md#names-of-the-files) |
| `[ICE-IO]` | File formats, output frequencies, the folder of the gas field | [Output & Probes](output.md#formats-and-frequencies) |
| `[ICE-Numerics]` | Time scheme, CFL number, reconstruction, limiter, Riemann solver, smoothing | [Numerics](numerics.md), [Advanced Setup](../advanced/index.md) |
| `[ICE-Multigrid]` | Grid levels and the iterations on each | [Grid Levels](../advanced/grid-levels.md) |
| `[ICE-Physics]` | The models | [Physical Models](models.md) |
| `[ICE-Phase]` | The properties of the condensed materials | [Material Constants](constants.md#constants-of-the-properties-and-the-evaporation) |
| `[ICE-Evaporation]` | The vapour and its interface with the drop | [Evaporation & Boiling](evaporation.md#evaporation) |
| `[ICE-Combustion]` | The constants of the burning models | [Combustion](combustion.md) |
| `[ICE-Solidification]` | The constants of the solidification | [Solidification](solidification.md) |
| `[ICE-FamilyN]` | One per family of drops: its closure | [Families & Closures](families.md) |
| `[ICE-Probes]`, `[<probe name>]` | The probes: where, what, how often | [Output & Probes](output.md#probes) |

Every key, with its default and allowed values, is in the [Parameter Registry](../reference/registry.md).
