# Evaporation & Boiling

## Evaporation

!!! example "Switch it on"
    ```ini
    [ICE-Physics]
    evaporation           = CEM

    [ICE-Phase]
    latent-heat           = 2.26e6

    [ICE-Evaporation]
    vapour-molar-mass     = 18.015
    vapour-specific-heat  = 0
    boiling-temperature   = 373.15
    lewis-number          = 1
    ```

`evaporation` is `none` by default; while it is, its constants are not used.

| Model | What it is |
|---|---|
| `d2-law` | the classical stagnant-film rate, driven by the thermal Spalding number |
| `CEM` | the mass Spalding number with the Ranz-Marshall convective correction |
| `CEM-B` | `CEM` with the gas properties at the 1/3-rule film temperature |
| `ASM` | Abramzon-Sirignano: the film model, with its own gas-side heat |
| `TC` | Tonini-Cossali: its own gas-side heat, Stefan flow included |

An evaporating material needs five quantities, and the run stops naming the one missing:

| Constant | Section | Or the table column |
|---|---|---|
| `latent-heat` | `[ICE-Phase]` | `Lv`, a function of temperature |
| `vapour-molar-mass` | `[ICE-Evaporation]` | `Mv` |
| `vapour-specific-heat` (0: the gas cp) | `[ICE-Evaporation]` | `Cpv`, a function of temperature |
| `boiling-temperature` (or `Tboil`, not both) | `[ICE-Evaporation]` | |
| `lewis-number` | `[ICE-Evaporation]` | |

### The vapour in the gas

The drops evaporate into the gas of their cell. Its vapour mass fraction is the gas's own: a coupler that knows the
species of the gas (hydra) sets it cell by cell. ICE alone takes a dry gas.

The mass fractions at the surface and in the gas are measured against the gas without its vapour, so the drops stop
evaporating where the gas is saturated at their surface temperature.

A drop never grows: ICE has no condensation. Where the vapour at its surface is no richer than the gas, the drop
exchanges heat only.

To switch evaporation off, set `evaporation = none`. The constant `vapour-mass-fraction` was removed, and the run
stops on it.

The saturation pressure follows the Clausius-Clapeyron curve through `boiling-temperature` at `boiling-pressure` (one
atmosphere unless given), or the `Psat` column of the property table when it has one
([Phase & Material Data](../phase.md)).

Two refinements:

| Key of `[ICE-Physics]` | Values (default) | Meaning |
|---|---|---|
| `evaporation-interface` | `VLE`, `LK` (`VLE`) | equilibrium at the surface, or Langmuir-Knudsen non-equilibrium, which needs the accommodation coefficient `alpha-e` of `[ICE-Evaporation]` |
| `evaporation-blowing` (every material) | `none`, `LK` (`none`) | the Stefan-blowing reduction of the convective heat; ignored under `ASM` and `TC` |

The run stops on `evaporation-interface = LK` with the `d2-law`. Theory: [Evaporation](../../theory/physics/evaporation/index.md).

## Conduction and boiling

!!! example "Switch it on"
    ```ini
    [ICE-Physics]
    evaporation       = CEM
    liquid-conduction = P2T
    boiling           = ZGR

    [ICE-Phase]
    k-liq  = 0.6
    mu-liq = 1e-3
    ```
    with the constants of the evaporation.

Both apply to an evaporating material only: the run stops on `P2T` or `ZGR` for a material that does not evaporate.

| Key of `[ICE-Physics]` | Values (default first) | Needs |
|---|---|---|
| `liquid-conduction` | `ITC` (uniform drop temperature), `P2T` (parabolic profile) | `P2T`: `k-liq` [W/(m K)] and `mu-liq` [Pa s], or the `Conductivity` and `Viscosity` columns |
| `boiling` | `clamp` (hold the vapour fraction below 1), `ZGR` (Zuo-Gomes-Rutland boiling branch) | |

Theory: [Conduction inside the drop](../../theory/physics/evaporation/internal-conduction.md),
[Boiling](../../theory/physics/evaporation/boiling.md).
