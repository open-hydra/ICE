# Exchange with the Gas

The drops and the gas exchange momentum and heat in every cell where both are present. This page gives the
correlations ICE uses for drag, convective heat and radiation, and the notation the other physics pages share.

```mermaid
flowchart LR
    gas(("Gas"))
    drops(("Drops"))
    gas -- "drag: momentum" --> drops
    gas -- "convection: heat" --> drops
    gas <-- "radiation: heat" --> drops
    drops -- "evaporation, combustion: mass" --> gas
```

| Exchange | Models | Theory |
|---|---|---|
| Momentum | drag | [below](drag.md) |
| Heat | convection, radiation | [below](heat.md#convective-heat-transfer) |
| Mass | evaporation, boiling | [Evaporation](../evaporation/index.md) |
| Mass | combustion, generated mass | [Combustion](../combustion/index.md) |
| Phase of the drop | freezing and melting | [Solidification](../solidification.md) |

!!! info "Switching it on"
    Drag and heat transfer are chosen in `[ICE-Physics]`, radiation by the emissivity of each material:
    see [Drag, Heat & Radiation](../../../user/configure/drag-heat.md#drag-and-heat-transfer).

## Notation

| Symbol | Meaning |
|---|---|
| $\rho_p$, $n$ | bulk density of the drops [kg/m³] and their number per unit volume [1/m³] |
| $\rho_{al}$ | density of the drop material itself [kg/m³] |
| $R_p$, $d_p$ | drop radius and diameter, from $\rho_p$, $n$ and $\rho_{al}$ |
| $\mathbf u_p$, $T_p$ | drop velocity and temperature (the mean temperature $\bar T$ when the drop is not uniform) |
| $\mathbf u_g$, $T_g$, $\rho_g$ | gas velocity, temperature and density |
| $\mu_g$, $k_g$, $c_{p,g}$ | gas viscosity, conductivity and specific heat |
| $\Delta\mathbf u = \mathbf u_g - \mathbf u_p$ | slip velocity |

## Dimensionless numbers

$$
Re = \frac{2\rho_g R_p |\Delta\mathbf u|}{\mu_g}, \qquad
Ma = \frac{|\Delta\mathbf u|}{\sqrt{\gamma R T_g}}, \qquad
Pr = \frac{\gamma}{\gamma-1}\frac{R\,\mu_g}{k_g}, \qquad
T_r = \frac{T_p}{T_g}.
$$

- $Re$ is built on the **diameter**.
- $T_r$ and $\gamma$ are used only by the compressible drag correlations.
