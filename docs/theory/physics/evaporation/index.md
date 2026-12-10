# Evaporation

A drop that evaporates loses mass to the gas as vapour, and its surface cools by the latent heat. The symbols are those
of [Exchange with the Gas](../exchange/index.md#notation).

!!! info "Switching it on"
    `evaporation = <model>` in `[ICE-Physics]`, its constants in `[ICE-Phase]` and `[ICE-Evaporation]`: see
    [Evaporation & Boiling](../../../user/configure/evaporation.md#evaporation).

## What evaporation changes in a cell

Every model returns a rate $\dot m$ **per drop**, negative while the drop loses mass. Per unit volume, the cell's drops
then lose:

- the mass $n\,|\dot m|$;
- the momentum that mass carries;
- the energy that mass carries, plus the latent heat $L_v$ needed to vaporise it.

The number of drops does not change: drops shrink, they never disappear. Their radius always follows from $\rho_p$ and
$n$.

## The surface temperature

The vapour leaves at the surface temperature $T_s$, which every gas-side model takes. Usually $T_s$ is the mean
temperature $\bar T$. It differs from it in two cases: inside a drop with a temperature profile
([conduction inside the drop](internal-conduction.md)), and in a boiling drop ([boiling](boiling.md)). Then the
energy of the cell reads

$$
\rho_p\frac{d\bar e}{dt} = n\left[\dot Q(T_s) + \dot Q_r(T_s) + \dot m(T_s)\,\big(L_v(T_s) + e(T_s) - e(\bar T)\big)\right],
\qquad \frac{d\rho_p}{dt} = n\,\dot m(T_s),
$$

with $e(T)$ the material's energy ($c\,T$, or the property table's). The vapour takes its enthalpy at $T_s$; the mean
temperature receives $e(\bar T) - e(T_s)$ per unit of evaporated mass.

## Saturation at the surface

All five models share one surface condition. The saturation pressure is the `Psat` column of the
[property table](../../../user/reference/phase-format.md#the-property-table) when there is one (linear between nodes, constant beyond
the ends). Otherwise it is the Clausius-Clapeyron curve through the boiling point:

$$
p_{sat}(T_p) = p_{B}\,\exp\left[-\frac{L_v M_v}{\mathcal{R}}
  \left(\frac{1}{T_p} - \frac{1}{T_{boil}}\right)\right],
$$

with $M_v$ the vapour molar mass, $T_{boil}$ the boiling temperature and $p_B$ the pressure it is given at (one
atmosphere by default).

From the saturation pressure:

1. The surface mole fraction is $X_s = p_{sat}/p$. It is capped at $1 - 10^{-12}$ once $p_{sat}$ reaches the gas
   pressure, so that every model still returns a finite rate while the drop boils.
2. $X_s$ becomes a mass fraction $Y_s$, through the molar mass of the gas without its vapour,
   $M_{dry} = (M_g - X_\infty M_v)/(1 - X_\infty)$, with $M_g$ the mixture's and $X_\infty = Y_\infty M_g/M_v$ the
   vapour mole fraction of the gas.
3. The Spalding mass-transfer number is

    $$
    B_M = \frac{Y_s - Y_\infty}{1 - Y_s}.
    $$

$Y_\infty$ is the vapour mass fraction of the gas of the cell, which a coupler gives (0, a dry gas, for ICE alone).
Evaporation stops when $Y_s$ falls to $Y_\infty$: a gas already saturated at the drop's temperature takes no more
vapour. The vapour diffusivity is $D_v = k_g/(\rho_g c_{p,g} Le)$, and $Sc = Pr\,Le$.

With the `Lv`, `Mv` and `Cpv` columns in the property table, $L_v$ and the vapour specific heat $c_{p,v}$ follow the
drop temperature wherever a model reads them, and $M_v$ is the column's value.
