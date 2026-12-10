# The Eulerian Description

ICE carries the dispersed phase as a continuum. Instead of tracking parcels, each cell
holds field values describing the particles inside it, and those fields obey
conservation laws of the usual form

$$
\frac{\partial \mathbf{U}}{\partial t} + \nabla \cdot \mathbf{F}(\mathbf{U}) = \mathbf{S}.
$$

The state is a **bulk density** $\rho_p$ — the mass of condensed material per unit
volume of mixture, in kg/m³ — together with a **number density** $n$, in m⁻³. Volume
fraction is never used, and the particle radius is not carried either: it follows from
the two,

$$
R_p = \left(\frac{3}{4\pi}\,\frac{\rho_p}{n\,\rho_{al}(T_p)}\right)^{1/3},
$$

where $\rho_{al}$ is the density of the material itself, either a constant value or a temperature-dependent quantity.

Both $\rho_p$ and $n$ are transported, and neither has a flux the other does not, so the local radius is free to vary in space. Nothing in ICE enforces a size distribution; separate sizes are represented by separate families.

## Source terms

$\mathbf{S}$ collects, for every closure,

- **drag**, as a relaxation of the particle velocity towards the gas over a time $\tau_p$, together with the work it does on the energy;
- **convective heat exchange** with the gas, through a Nusselt number;
- **radiative exchange** with the gas, as a grey body;
- **mass transfer** to the gas, by evaporation or burning. The leaving mass carries its own enthalpy and momentum
  out of the condensed phase, and the latent heat is applied to it in the energy equation. The number density has no
  source, so the drops shrink rather than vanish.

The latent heat of fusion of a solidifying material has no term of its own: it is inside the energy, and it reaches
the gas through the convective exchange.

The expressions are in the physics pages ([Exchange with the Gas](../exchange/index.md), [Evaporation](../evaporation/index.md), [Combustion](../combustion/index.md)). All of them vanish when no gas
field is present, which is the 0-way coupled mode.

## Several families

Each family has its own closure. The families are advanced one after another inside each time step, over the same
mesh and against the same gas field. A polydisperse cloud is represented by giving each size its own family.

The families do not interact, with one exception: the oxide a burning family generates can be born in another family
([Generated mass](../combustion/generated-mass.md)).
