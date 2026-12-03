# Inlets & Extrapolation

## Inlets (`401`–`403`, `411`, `413`) { #inlets }

An inlet prescribes a mass flux, a direction, a temperature and a particle radius.
The codes differ in what is absolute and what is a ratio to the local gas:

| Code | Data | Mass flux | Speed | Temperature |
|---|---|---|---|---|
| `401` | `k kV alpha beta kT rp`, then `G` | ratios to the gas flow, plus `G` (below) | `kV` × the gas speed | `kT` × the gas temperature |
| `402` | `gp v alpha beta Tp rp` | `gp`, in kg s⁻¹ m⁻² | `v`, absolute | `Tp`, absolute |
| `403` | `gp kV alpha beta Tp rp` | `gp`, in kg s⁻¹ m⁻² | `kV` × the gas speed | `Tp`, absolute |
| `411` | `k delta alpha beta kT rp`, then `G` | as `401` | the [ratio over `delta`](#acceleration-length) × the gas speed | as `401` |
| `413` | `gp delta alpha beta Tp rp` | as `403` | the [ratio over `delta`](#acceleration-length) × the gas speed | as `403` |

- **Direction.** `alpha beta` written as `normal normal` (the usual choice) inject
  along the inward normal of the face. Written as numbers, they are angles in the global
  frame: $\alpha$ in the $x$–$y$ plane from $x$, and $\beta$ out of it, giving the
  direction $(\cos\beta\cos\alpha, \cos\beta\sin\alpha, \sin\beta)$. One `normal` and
  one number is refused.
- **Number density.** It follows from the radius `rp`:
  $n = \rho_p / \big(\rho_{al}(T_p)\tfrac43\pi r_p^3\big)$, with the material density
  at the inlet temperature (from the property table, or the constant `density`).
- **Dispersion.** The Gaussian closures inject a dispersion of $10^{-6}$: an
  effectively monokinetic stream.
- **A reversed inlet.** Where the particles at the face are already leaving, the inlet
  acts as an extrapolation, so it never injects against an outflow.
- **Known limitation: an injection slower than the first cell.** With the Saurel flux
  (`riemann-solver`, the MK default) the inlet face, as any face, carries the injected
  density at the mean of the injected normal speed $v_{gh}$ and the first cell's $u_1$.
  Where the drag has made the first cell faster than the injection, as with a speed ratio
  below 1 (`kV` < 1, or a `411` / `413` whose ratio is below 1), the particle mass flux
  that enters exceeds the record's by about $(1 + u_1/v_{gh})/2$. How much depends on how
  far the particle relaxes inside the first cell: little when that cell is short against
  $U\tau$. On a 1-D duct (Stokes drag, $U\tau$ = 3.1 mm, 10 mm cells) the steady flux
  over the record's is 1.640 with first-order reconstruction and 1.387 with MUSCL at a
  speed ratio of 0.3786, 1.165 and 1.105 at 0.7, and 1.000 at 1. A `402` whose speed is
  below the first cell's is affected the same way (not measured), and the Rusanov and HLLE
  fluxes (IG, AG) were not measured. Not corrected yet.
- **A zero mass flux.** The face acts as a symmetry: this is how a partly active inlet
  face is written.
- **Without gas.** `401` and `403` take values from the gas, so an uncoupled run
  refuses them; use `402`.

### The mass flux of `401`

`401` shares the gas flow among all the dispersed phases of the cell, as ATLAS BCB
computes it. With $krho_{tot}$ the sum of `krho` over every `401` population of the
cell and $G$ the sum of `gp` over its `402` and `403` ones, ATLAS writes
$k = krho/(1-krho_{tot})$ as the first value and $G$ as the tenth. Family $i$ then
injects the mass flux

$$
k_i\,(\rho_g u_{g,n} + G)
$$

along the normal. With the direction given as angles, the gas part
carries the cosine between the direction and the normal, and $G$ does not. $G$ only
counts where it is positive and the injection moves into the domain. A `401` line without the tenth value comes from an
older ATLAS: regenerate the file with ATLAS BCB. A negative $k$, or a $G$ that is
negative or not finite, stops the setup.

### Acceleration length (`411`, `413`) { #acceleration-length }

ATLAS writes `411` or `413` for a `401` or `403` inlet section that gives an acceleration
length `delta`: the same record, with `delta` in metres in place of `kV`. The particles
are taken as released at rest at the face and accelerated by the drag of the
run over the distance `delta`. Their speed ratio $K$ to the gas is the one a particle
reaches there, in a gas at the constant speed $U$ of the cell (`411`: its velocity along
the inward normal, as for `401`; `413`: its speed, as for `403`):

$$
\frac{dv}{dt} = \frac{U - v}{\tau(U - v)}, \qquad v(0) = 0, \qquad K = \frac{v}{U} \text{ where } x = \delta
$$

$\tau$ is the relaxation time of the source term at the slip $U - v$: the `drag` law of
`[ICE-Physics]`, the record's radius, the material density at the inlet temperature, and
the temperature ratio $T_p/T_g$ of the injection. With $v = U(1 - e^{-W})$, ICE integrates
$dx/dW = U(1 - e^{-W})\,\tau(U e^{-W})$ by Simpson's rule in steps of 0.05 in $W$, and
bisects the step where $x$ reaches `delta`; past $W = 40$, $K = 1$. In the Stokes regime
$K$ solves $-\ln(1 - K) - K = \delta / (U\tau)$. IGLOO computes the same ratio for each
parcel.

- **Where it is computed.** At a ghost fill, for each face cell and family. Each record
  keeps its last ratio with the exact bits of its inputs (gas speed, density, viscosity,
  temperature, $\gamma$, $R$, the inlet temperature, the material density, the radius,
  `delta`, the drag law) and reuses it while none of them changes, which gives the same
  bits as computing it again: a gas frozen over ICE's iterations costs one ratio per record.
- **Mass flux.** The `411` density divides by $K$ as the speed multiplies by it, so the
  mass flux is that of the `401` record; a `413` divides its `gp` by the injected speed,
  as `403` does. That is the mass flux of the injected state: with $K < 1$ the face lets
  in more (the known limitation under [Inlets](#inlets)).
- **Gas not entering.** Where the gas does not move into the domain ($U \le 0$), $K = 1$.
  The first fill where this happens prints one line.
- **Refused.** A `delta` that is zero, negative or not finite, and a `411` or `413` with a
  mass flux under `drag = NoDrag` (a particle released at rest would never move), stop
  the setup. A ratio that is not a positive finite number stops the run, naming the face
  and the family.
- **Cost.** One ratio costs about 7 µs for a 400 µm family and 70 µs for a 1 µm one
  (the march runs to $W = 40$). With the ratio reused, 400 face cells of a 1 µm family cost
  11.1 ms per iteration on one thread against 10.3 ms for the same `401` face (66.6 ms
  when every fill computed it).

The setup prints the number of `411` and `413` records and the range of `delta`.

## Extrapolation (`400`)

The ghost copies the interior cell, so the gradient across the face is zero: the cloud
leaves freely.

Particles can also *enter* through such a face, with the state of the boundary cell.
Since that is rarely intended, ICE reports it:

- a line the first time particles enter through the `400` faces of a block face (per
  family and grid level), with the iteration and how fast they enter compared with the
  signal speed of the cloud;
- another line each time that speed grows more than tenfold;
- at the end of a standalone run, which faces let particles in.

Only cells that hold particles (density above $10^{-6}$ kg/m³) moving in faster than
round-off count.
