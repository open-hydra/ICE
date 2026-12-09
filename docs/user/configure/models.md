# Physical Models

A material needs its **models** and the **constants** they read:

```mermaid
flowchart LR
    P["[ICE-Physics]<br/>the models"]
    I["[ICE-Phase], [ICE-Evaporation],<br/>[ICE-Combustion], [ICE-Solidification]<br/>constants"]
    L["phase.txt<br/>one line per material:<br/>its name, groups and constants"]
    M(("a material"))
    P --> M
    I -- "wins" --> M
    L --> M
```

- **The models** are chosen in `[ICE-Physics]` of `input.ini`, and nowhere else.
- **The constants** come from `input.ini` or from the phase file, which ATLAS writes
  ([where a constant comes from](constants.md#where-a-constant-comes-from)).
- **The tabulated properties** are in the property table ([Phase & Material Data](../phase.md)).

At set-up ICE prints the models of each material, and each constant with the file it comes from. Drag, heat transfer,
radiation, evaporation and combustion act in a coupled run only
([Standalone or coupled](../gas-field.md#standalone-or-coupled)); solidification acts in any run.

| Model | Switch it on | Its constants | Theory |
|---|---|---|---|
| Drag | `drag = <name>` | | [Drag](../../theory/physics/exchange/drag.md) |
| Convective heat | `heat-transfer = <name>` | | [Convective heat](../../theory/physics/exchange/heat.md#convective-heat-transfer) |
| Radiation | `emissivity` > 0 | `[ICE-Phase]` | [Radiation](../../theory/physics/exchange/heat.md#radiation) |
| Evaporation | `evaporation = <model>` | `[ICE-Phase]`, `[ICE-Evaporation]` | [Evaporation](../../theory/physics/evaporation/index.md) |
| Conduction inside the drop | `liquid-conduction = P2T` | `[ICE-Phase]` | [Conduction](../../theory/physics/evaporation/internal-conduction.md) |
| Boiling | `boiling = ZGR` | | [Boiling](../../theory/physics/evaporation/boiling.md) |
| Solidification | `solidification = on` | `[ICE-Solidification]` | [Solidification](../../theory/physics/solidification.md) |
| Combustion | `combustion = direct` or `Beckstead` | `[ICE-Combustion]` | [Combustion](../../theory/physics/combustion/index.md) |

## Models of each material

`drag`, `heat-transfer` and `evaporation-blowing` hold for every family. The other models take **one word for every
material, or one word per material** in the order of the phase file:

```ini
[ICE-Physics]
drag           = Schiller-Naumann
heat-transfer  = Ranz-Marshall
evaporation    = CEM none      ; the first material evaporates
solidification = off on        ; the second one freezes
```

A material's model holds for **all its groups**. Words beyond the number of materials are ignored, with a warning that
lists them; fewer words than materials (but more than one) stop the run.

## Different models in one substance

To give groups of one substance different models, write the substance on **several lines of the phase file**, each with
its own name, groups and constants (`water-small 2 ...`, `water-large 1 ...`). Each line is then a material: it takes
its own word, its own value of each constant in `input.ini`, and its own zone of the property table.
