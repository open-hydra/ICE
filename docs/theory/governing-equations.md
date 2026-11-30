# Governing Equations

## Eulerian description of the condensed phase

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

## The closure problem

At the kinetic level the cloud is a distribution $f(\mathbf{x},\mathbf{v},t)$ over
particle velocity. The moments of $f$ give the fields above, and the flux of each
moment involves the next one, so the hierarchy has to be closed. ICE offers three
closures:

| Closure | Velocities in a cell | Variables | Signal speed | Two crossing streams ([test](../vv/crossing-jets.md)) |
|---|---|---|---|---|
| MK, monokinetic | one | 6 | none | merge into a $\delta$-shock |
| IG, isotropic Gaussian | spread equally in every direction | 7 | $\sqrt{3P/\rho_p}$ | merge, then spread as one jet |
| AG, anisotropic Gaussian | spread differently by direction | 12 | $\sqrt{3P_{nn}/\rho_p}$, by direction | cross, diffused |

### MK — monokinetic

Every particle in a cell shares one velocity: $f$ is a Dirac delta in $\mathbf{v}$.
Six variables,

$$
\mathbf{P} = (\rho_p,\ u,\ v,\ w,\ T_p,\ n), \qquad
\mathbf{U} = \Big(\rho_p,\ \rho_p u,\ \rho_p v,\ \rho_p w,\
                  \rho_p\big[e(T_p) + \tfrac12 |\mathbf{u}|^2\big],\ n\Big).
$$

The flux carries each quantity at the local velocity and nothing else:

$$
\mathbf{F}\cdot\hat{\mathbf n} = u_n\,\mathbf{U}, \qquad u_n = \mathbf{u}\cdot\hat{\mathbf n}.
$$

There is no particle pressure, so the sound speed is zero and the system is only
weakly hyperbolic. Two streams that should cross cannot: the monokinetic assumption
has no way to hold two velocities in one cell, and the crossing becomes a
$\delta$-shock. This is the closure's defining limitation, not an artefact of the
discretisation, and it is what the [crossing-jets](../vv/crossing-jets.md) case
measures.

### IG — isotropic Gaussian

$f$ is a Maxwellian of uniform width: one extra scalar $P$, the velocity dispersion,
which acts exactly like a pressure. Seven variables,

$$
\mathbf{P} = (\rho_p,\ u,\ v,\ w,\ P,\ T_p,\ n),
$$

with the energy variable $E = \rho_p|\mathbf{u}|^2 + 3P$ and the flux

$$
\mathbf{F}\cdot\hat{\mathbf n} =
\Big(\rho_p u_n,\ \ \rho_p u_n\mathbf{u} + P\hat{\mathbf n},\ \
     \rho_p u_n|\mathbf{u}|^2 + 5Pu_n,\ \ \dots,\ n u_n\Big).
$$

The total energy $\rho_p e(T_p) + \tfrac12 E$ is carried with $u_n\,\rho_p\big(e(T_p) +
\tfrac12|\mathbf{u}|^2\big) + \tfrac52 P u_n$: the pressure work is half the $5Pu_n$ of $E$.
The system is strictly hyperbolic, with sound speed

$$
a = \sqrt{3P/\rho_p}.
$$

**Near-empty cells.** A cell at or below the empty-cell density ($10^{-6}$ kg/m³) keeps
its dispersion $P/\rho_p$ at or below $\theta_{cap} = 1$ m²/s²: the conversion to the
primitives caps $P$ at $\rho_p\theta_{cap}$, removing $\tfrac32(P - \rho_p\theta_{cap})$
of energy and leaving the temperature as it is.

- Without the cap, a cell holding $10^{-20}$ kg/m³ with the inlet's $P = 10^{-6}$ Pa
  would carry a signal speed of $1.7\times10^{7}$ m/s, and spread its mass into cells the
  stream never reaches.
- With the cap, such a cell keeps its initial content, as an MK cell always does. Empty
  cells that start cold stay cold where nothing arrives, and their temperature residual
  levels off (the stop criterion, on the density, is unaffected). To get an isothermal
  field, start the empty cells at the gas temperature.

### AG — anisotropic Gaussian

$f$ is a Maxwellian whose width differs by direction: the dispersion becomes a
symmetric tensor $P_{ij}$. Twelve variables,

$$
\mathbf{P} = (\rho_p,\ u,\ v,\ w,\ P_{11},\ P_{12},\ P_{13},\ P_{22},\ P_{23},\ P_{33},\ T_p,\ n),
$$

with the conservative form $\rho_p u_i u_j + P_{ij}$ for the six tensor components.

- **Shear.** The off-diagonal terms let the closure carry a shear: two streams crossing at
  an angle show up as a $P_{12}$ that the transport equation then carries along. The
  [Berthon Riemann problems](../vv/berthon.md) check it.
- **Energy.** The total energy $\rho_p e(T_p) + \tfrac12(\rho_p|\mathbf{u}|^2 + P_{11} + P_{22} + P_{33})$
  is carried at $u_n$, plus the pressure work $\mathbf{u}\cdot(\mathsf{P}\hat{\mathbf n})$.
- **Waves.** Across a face of normal $\hat{\mathbf n}$ the waves travel at $u_n$ and
  $u_n \pm a_n$, with

    $$
    a_n = \sqrt{3P_{nn}/\rho_p}, \qquad P_{nn} = \hat{\mathbf n}\cdot\mathsf{P}\,\hat{\mathbf n},
    $$

    so a dispersion that differs by direction gives a signal speed that does too.

**Near-empty cells.** The tensor is scaled by one factor down to the trace
$3\rho_p\theta_{cap}$ when its trace is larger, which keeps it positive definite. A cell with
$\rho_p \le 0$ or a non-positive trace can get a meaningless factor, but such a cell has
$\rho_p < 10^{-25}$, and the density floor then overwrites the whole tensor.

## Energy and temperature

In all three closures the particle temperature enters through the internal energy per
unit mass $e(T_p)$ of the condensed material. With a constant specific heat $c_s$, the
`specific-heat` of `[ICE-Phase]` or a constant `Cp` column of the
[property table](../user/reference/phase-format.md#the-property-table), it is $e = c_s T_p$, and
$T_p$ follows from the energy variable in one division. With a `Cp` column that varies, it
is the table's enthalpy less the value its first segment extrapolates to at 0 K,

$$
e(T) = h(T) - h_{off}, \qquad
h_{off} = h(T_{min}) - T_{min}\,\big[h(T_{min}+1) - h(T_{min})\big],
$$

linear between the rows, continued down to $e(0) = 0$ along the first segment and above
$T_{max}$ along the last one. $T_p$ is recovered by inverting that line, which increases
with $T$, with a bisection on the rows. $e$ is then the integral of the tabulated $c_s$:
it does not depend on the datum of the enthalpy column, and an empty cell keeps a
temperature near zero, as it does with a constant $c_s$.

A family of a solidifying material carries $\rho_p f$ and $\rho_p \chi$ after $n_p$, the frozen and nucleated
fractions, and its energy per unit mass includes the latent part, $e = c_l T_p - f\,L(T_p)$; $T_p$, $f$ and $\chi$
follow from the energy and the transported $\chi$ (see [Solidification](solidification.md#solidification)).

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

The expressions are in the physics pages ([Drag & Heat Transfer](drag-heat.md), [Evaporation](evaporation.md), [Combustion](combustion.md)). All of them vanish when no gas
field is present, which is the 0-way coupled mode.

## Several families

Each family has its own closure. The families are advanced one after another inside each time step, over the same
mesh and against the same gas field. A polydisperse cloud is represented by giving each size its own family.

The families do not interact, with one exception: the oxide a burning family generates can be born in another family
([Generated mass](combustion.md#generated-mass)).
