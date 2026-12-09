# Initial Conditions

ICE reads its initial state from one file, `INPUT/ic.tec`, which holds the
**mesh and the state together**: the node coordinates first, then the variables of
every family at the cell centres. There is no separate mesh file.

The format is set by `ic-format`: Tecplot ASCII by default, binary Tecplot
(`ic.szplt`), or VTK (`ic.vtm` with its block files).

## Variable order

The families follow one another, and each brings the variables of its closure:

| Closure | Variables, in order |
|---|---|
| MK | `rho_p` `u_p` `v_p` `w_p` `T_p` `n_p` |
| IG | `rho_p` `u_p` `v_p` `w_p` `P_p` `T_p` `n_p` |
| AG | `rho_p` `u_p` `v_p` `w_p` `P11_p` `P12_p` `P13_p` `P22_p` `P23_p` `P33_p` `T_p` `n_p` |

A family of a [solidifying](../theory/physics/solidification.md#liquid-plateau-or-solid) material has two more
variables after `n_p`: `f_p`, the frozen fraction, and `chi_p`, the nucleated fraction.
They may be left out of the file for every solidifying family at once: ICE then takes
a particle at or below `T-nuc` as solid, and above it as liquid.

!!! warning "Order, not names"
    ICE writes the names with the family number appended (`rho_p1`, `u_p1`, …, then
    `rho_p2`), but it **reads by position**. A file with the variables in another
    order is read without complaint, and gives a wrong answer.

| Symbol | Meaning | Units |
|---|---|---|
| $\rho_p$ | bulk density: particle mass per unit volume of mixture | kg/m³ |
| $u_p, v_p, w_p$ | particle velocity | m/s |
| $P$, $P_{ij}$ | velocity dispersion (IG: a scalar, AG: a symmetric tensor) | Pa |
| $T_p$ | particle temperature | K |
| $n_p$ | number density | m⁻³ |

There is no radius variable: $\rho_p$ and $n_p$ fix it. For particles of radius $R_p$
at bulk density $\rho_p$, set

$$
n_p = \frac{\rho_p}{\rho_{al}\,\tfrac43\pi R_p^3},
$$

with $\rho_{al}$ the density of the material.

The Gaussian closures need a strictly positive dispersion, even for a cloud meant to
be monokinetic. The shipped cases use $10^{-6}$, the value ICE also gives the
particles an inlet injects.

The layout of the file is in [Initial-Condition Format](reference/initial-conditions.md).
