# Inlets & Extrapolation

## Inlets (`401`–`403`) { #inlets }

An inlet prescribes a mass flux, a direction, a temperature and a particle radius.
The three codes differ in what is absolute and what is a ratio to the local gas:

| Code | Data | Mass flux | Speed | Temperature |
|---|---|---|---|---|
| `401` | `k kV alpha beta kT rp`, then `G` | ratios to the gas flow, plus `G` (below) | `kV` × the gas speed | `kT` × the gas temperature |
| `402` | `gp v alpha beta Tp rp` | `gp`, in kg s⁻¹ m⁻² | `v`, absolute | `Tp`, absolute |
| `403` | `gp kV alpha beta Tp rp` | `gp`, in kg s⁻¹ m⁻² | `kV` × the gas speed | `Tp`, absolute |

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
