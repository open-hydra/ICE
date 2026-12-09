# Coupling with the Gas

The drops and the gas can be coupled in three ways:

| Mode | The gas | What ICE does with it |
|---|---|---|
| Standalone | none | the cloud moves with no exchange: every source term is zero |
| One way | a frozen field, `INPUT/gas.tec` | the drops exchange momentum, heat and mass with it; the gas does not change |
| Two way | another solver's, a coupler hands it to ICE at every step (hydra-MI2) | the drops and the gas exchange both ways |

The source terms are those of [Exchange with the Gas](exchange/index.md), [Evaporation](evaporation/index.md) and
[Combustion](combustion/index.md), in all modes. This page describes what two-way coupling adds: what the gas receives,
what it tells the drops, and how the two advance in time together. The calls a coupler makes are on the
[Coupling Interface](../../development/coupling.md) page.

## What the gas receives

Per unit volume and time, a family gives the gas the opposite of what its drops gain: the mass that evaporates or
burns, the momentum of the drag and of that mass, the heat exchanged and the energy of that mass. Two parts are kept
apart:

- **the generated mass**, the oxide of a burning metal, which leaves the drops but is born as drops of another family
  ([Generated mass](combustion/generated-mass.md)): the gas does not receive it;
- **the heat of reaction**: a gas of one species adds it to its energy, while a gas whose species carry their
  formation enthalpies gains it from the change of species.

The energies are on ICE's datum, the material's $e(T)$ plus the kinetic energy; a gas whose energy has another datum
adds its own offsets.

**Over a step of several stages** the source changes from stage to stage. ICE keeps the stage sources weighted as the
Runge-Kutta update weighs the stages ([Runge-Kutta schemes](../numerics/time/index.md)): $r_1$ (Euler), $(r_1 + r_2)/2$
(RK2), $r_1/6 + r_2/6 + 2r_3/3$ (RK3). The gas therefore receives, over the step, exactly what the family lost.

**A burn-out** in a time-accurate run empties a cell at once, at the end of a step
([Burn-out](combustion/burn-out.md)). What the cell held is kept as an amount, not a rate, and the coupler hands it to
its gas over its own steps.

## What the drops see of the gas

Besides the gas state (density, velocity, temperature, gas constant, ratio of specific heats, viscosity and
conductivity), a coupler can give each material one number per cell, the **gas fraction**:

| Material | Gas fraction | Effect |
|---|---|---|
| evaporating | the mass fraction $Y_\infty$ of its vapour in the gas | the Spalding number takes it: evaporation stops where the gas is saturated at the drop's surface ([Saturation at the surface](evaporation/index.md#saturation-at-the-surface)) |
| burning by Beckstead's law | the effective oxidiser mole fraction $X_{eff} = \sum_s w_s X_s$ | the burning rate is proportional to it ([Beckstead model](combustion/beckstead.md)) |

Without it, a material sees a dry gas ($Y_\infty = 0$) and a pure oxidiser ($X_{eff} = 1$), as ICE running alone does.

## One step for the drops and the gas

In a time-accurate run, the drops and the gas advance over the same step. Each solver takes its step with the other's
state held at the start of the step (or of the stage, below), so the exchange is explicit for both. The step must then
be short not only for the drops to relax to the gas, but for the gas to relax to the drops: with a heavy load the gas
relaxes faster than the drops do, and a longer step makes the exchange oscillate, then grow. In each cell the step is
at most

$$
\Delta t \le \frac{f}{\max_p r_p + \sum_p r_{g,p}},
$$

with $f$ the `tau-factor`, $r_p$ the rate at which the drops of family $p$ relax to the gas and $r_{g,p}$ the rate at
which they make the gas relax to them:

| | $r_p$ | $r_{g,p}$ |
|---|---|---|
| Slip | $1/\tau_p$ | $\rho_p/(\rho_g\,\tau_p)$ |
| Temperature | $h\,n_p/(\rho_p c_p)$ | $h\,n_p/(\rho_g c_{v,g})$ |

$h$ is the heat one drop exchanges per kelvin, by conduction and radiation. For one family under Stokes drag, the slip
row gives $f\,\tau_p/(1 + \rho_p/\rho_g)$: a load equal to the gas density halves the step the drops alone would
take. This bound joins the others of [the time step](../numerics/time/time-step.md); `tau-factor = 0` switches it off.

## Stage by stage

ICE can also take its step stage by stage, with the gas: a partitioned Runge-Kutta scheme in which, before each stage,
the coupler hands ICE the gas of that stage's state, and the gas takes its own stage with ICE's.

```mermaid
sequenceDiagram
    participant G as Gas
    participant I as ICE
    Note over G,I: the start of the step: Δt, the state saved
    loop stage k = 1 .. s
        G->>I: the gas of stage k
        Note over I: stage k of every family
        I->>G: the sources of stage k
        Note over G: stage k of the gas
    end
    Note over I: the burn-out, the generated mass born
    I->>G: the step's rates, weighted by stage
```

The families of ICE do not meet within a step: each takes its own sources, fluxes and update. So taking every stage of
one family before the next family's, as ICE alone does, and taking stage $k$ of every family before stage $k+1$, as
the coupled scheme does, give the same step. What changes is the gas each stage sees: the gas of that stage, not the
gas of the start of the step.

The events that end a step, the burn-out and the birth of the generated mass, act once, after the last stage of every
family.
