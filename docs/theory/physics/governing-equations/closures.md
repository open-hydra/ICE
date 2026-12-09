# Closures

At the kinetic level the cloud is a distribution $f(\mathbf{x},\mathbf{v},t)$ over
particle velocity. The moments of $f$ give the fields above, and the flux of each
moment involves the next one, so the hierarchy has to be closed. ICE offers three
closures:

| Closure | Velocities in a cell | Variables | Signal speed | Two crossing streams ([test](../../../vv/crossing-jets.md)) |
|---|---|---|---|---|
| MK, monokinetic | one | 6 | none | merge into a $\delta$-shock |
| IG, isotropic Gaussian | spread equally in every direction | 7 | $\sqrt{3P/\rho_p}$ | merge, then spread as one jet |
| AG, anisotropic Gaussian | spread differently by direction | 12 | $\sqrt{3P_{nn}/\rho_p}$, by direction | cross, diffused |

## MK — monokinetic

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
discretisation, and it is what the [crossing-jets](../../../vv/crossing-jets.md) case
measures.

## IG — isotropic Gaussian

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

## AG — anisotropic Gaussian

$f$ is a Maxwellian whose width differs by direction: the dispersion becomes a
symmetric tensor $P_{ij}$. Twelve variables,

$$
\mathbf{P} = (\rho_p,\ u,\ v,\ w,\ P_{11},\ P_{12},\ P_{13},\ P_{22},\ P_{23},\ P_{33},\ T_p,\ n),
$$

with the conservative form $\rho_p u_i u_j + P_{ij}$ for the six tensor components.

- **Shear.** The off-diagonal terms let the closure carry a shear: two streams crossing at
  an angle show up as a $P_{12}$ that the transport equation then carries along. The
  [Berthon Riemann problems](../../../vv/berthon.md) check it.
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
