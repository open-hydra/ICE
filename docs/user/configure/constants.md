# Material Constants

The constants of a material come from `input.ini` or from the [phase file](../phase.md#the-phase-file). Some may
also be a column of the property table.

## Where a constant comes from

| `input.ini` | Phase file | ICE takes |
|---|---|---|
| a value | 0 or missing | the value of `input.ini` |
| `-` or missing | a value | the value of the phase file |
| a value | a value | the value of `input.ini`, **with a warning** that gives both, even when they are equal |
| `-` or missing | 0 or missing | nothing: **the run stops** if a model of the material needs the constant |

In `input.ini` each constant takes **one value per material**, in the order of the phase file. `-` leaves the value of
a material to the phase file (or to the property table):

```ini
[ICE-Solidification]
T-melt = - 2300       ; the first from the phase file, the second from here
```

!!! warning "0 in the two files"
    In `input.ini` 0 is a value; in the phase file it means "not given". A constant that must be 0, such as
    `vapour-mass-fraction` in dry air or `q-comb` without heat of reaction, goes in `input.ini`.

Some constants may also be a column of the property table:
[Columns and constants together](#columns-and-constants-together).

## Constants of the properties and the evaporation

One value per material, in the order of the [phase file](../phase.md#the-phase-file) (`emissivity = 0.3 0.8` for two
materials); another count stops the run. Which file wins, and what `-` and 0 mean, is in
[Where a constant comes from](#where-a-constant-comes-from).

| Constant | Section | Unit | Needed by | Or the column |
|---|---|---|---|---|
| `density` | `[ICE-Phase]` | kg/m³ | a material without a table | `Density` |
| `specific-heat` | `[ICE-Phase]` | J/(kg K) | a material without a table | `Cp` |
| `emissivity` | `[ICE-Phase]` | – | none: without it, no [radiation](drag-heat.md#radiation) | `Emissivity` |
| `latent-heat` | `[ICE-Phase]` | J/kg | [evaporation](evaporation.md#evaporation), `combustion = direct` | `Lv` |
| `k-liq` | `[ICE-Phase]` | W/(m K) | [`liquid-conduction = P2T`](evaporation.md#conduction-and-boiling) | `Conductivity` |
| `mu-liq` | `[ICE-Phase]` | Pa s | `liquid-conduction = P2T` | `Viscosity` |
| `vapour-molar-mass` | `[ICE-Evaporation]` | kg/kmol | evaporation | `Mv` |
| `vapour-specific-heat` | `[ICE-Evaporation]` | J/(kg K) | evaporation (0: the gas cp) | `Cpv` |
| `boiling-temperature` (or `Tboil`) | `[ICE-Evaporation]` | K | evaporation | |
| `boiling-pressure` | `[ICE-Evaporation]` | Pa | none: 101325 when not given | |
| `lewis-number` | `[ICE-Evaporation]` | – | evaporation | |
| `vapour-mass-fraction` | `[ICE-Evaporation]` | – | evaporation | |
| `alpha-e` | `[ICE-Evaporation]` | – | `evaporation-interface = LK` | |

The constants of the other models are in [Combustion](combustion.md) and
[Solidification](solidification.md).

## Columns and constants together

A material may have both a column and the constant of the same quantity:

| Quantity | Constant in `input.ini` | Constant in the phase file |
|---|---|---|
| `emissivity`, `k-liq`, `mu-liq`, `vapour-specific-heat` | it replaces the column, with a warning | the run stops |
| `latent-heat`, `vapour-molar-mass` | the run stops | the run stops |
| `density`, `specific-heat` | accepted, with a warning, if it equals a constant column; else the run stops | never there |

- The run stops where another input depends on the column: `Lv` and `Mv` go with `Psat`, `Cp` with the enthalpy, and
  the initial condition was made with the table's density.
- `-` leaves a material to its column. With two materials, `latent-heat = - 2.26e6` takes the first from the table and
  gives the second, which has no column, its value.

At setup ICE prints the tabulated vapour values of each evaporating material: $L_v$ at
298.15 K, which becomes its scalar latent heat, and $L_v$, $M_v$ and $c_{p,v}$ at the
boiling temperature.
