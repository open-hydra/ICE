# Boundary Conditions

ICE reads its boundary conditions from `INPUT/part-bc.txt`, a table written by
[ATLAS BCB](https://open-hydra.github.io/ATLAS/user-guide/bcb/). The type of each face
is chosen in ATLAS; ICE applies the table.

Every block has two layers of ghost cells around it. A boundary condition sets the
ghost cells, and the flux through the boundary face is then computed from them with
the same reconstruction and Riemann solver as an interior face.

## Boundary codes

| Code | Type | What ICE does |
|------|------|---------------|
| `0` | None | The ghost copies the interior cell, and no flux crosses. For the faces of a direction the mesh does not resolve, such as faces 5 and 6 of a planar 2-D case |
| `101` | Connection | The ghost cells come from the neighbouring block; the flux through the face is computed once, for both blocks |
| `201` | Periodic | As `101` |
| `102` | Chimera | Each ghost layer is a weighted blend of donor cells of an overlapping block ([below](#chimera)) |
| `105`, `106` | Cut-overlap | A face of an owner block inside the block it cuts (`105`), and a face of the cut block inside the owner (`106`), with the cut file `INPUT/<prefix>cut.txt`: the flux crosses the cut through pieces ([below](#cut-overlap)) |
| `200` | Axisymmetry | The side faces of an axisymmetric wedge ([below](#axisymmetry-200)) |
| `300` | Symmetry | Reflects the cloud, or lets it leave ([below](#symmetry-and-walls-300-301)) |
| `301` | Wall | As `300` |
| `400` | Extrapolation | The ghost copies the interior cell: a zero-gradient outflow ([below](#extrapolation-400)) |
| `401` | Inlet, as ratios to the gas | [Inlets](#inlets) |
| `402` | Inlet, absolute values | [Inlets](#inlets) |
| `403` | Inlet, the speed as a ratio to the gas | [Inlets](#inlets) |
| `411` | A `401` whose speed comes from an acceleration length | [Acceleration length](#acceleration-length) |
| `413` | A `403` whose speed comes from an acceleration length | [Acceleration length](#acceleration-length) |

Any other code stops ICE at setup.

## File format

There is one record per boundary **cell**. A record starts with the line

```
block  i  j  k  face  code
```

followed by the data lines its code needs. The faces are numbered 1 and 2 for the low
and high $i$ sides, 3 and 4 for $j$, 5 and 6 for $k$. The cell is the interior cell
against the face, so a face-2 record has $i = n_x$, a face-4 record $j = n_y$.

A block has $2\,(n_y n_z + n_x n_z + n_x n_y)$ boundary cells, and the table holds one
record for each. A header line whose sixth column is not `0` or a three-digit code
stops the run, naming the record: that is what a file in an older format looks like.

### Several families

A phase can have several materials, each with several populations
(`<material> <populations>` in the ATLAS phase file). ATLAS then writes the whole table
once per (material, population) pair: the copies differ only in the data of their inlet
records. ICE matches them with its families:

| Copies in the file | What ICE does |
|---|---|
| 1 | Every family uses it. This is the single-population case. |
| One per family | Copy *c* belongs to family *c*. ICE identifies the copies by their order, so the file must keep ATLAS's: blocks in mesh order, the copies of a block together, each copy over the same cells. |
| Any other number | The setup stops: binding a wrong copy would inject the wrong particles without any other sign. |

For example, a phase with two materials, the first in two populations, needs three
`[ICE-FamilyN]` sections; family 3 is the second material.

## Symmetry and walls (`300`, `301`)

The ghost copies the interior cell with its velocity mirrored about the face (for AG,
the dispersion tensor too, $\mathsf{P}' = H\mathsf{P}H$ with
$H = I - 2\hat{\mathbf n}\hat{\mathbf n}^T$). A cloud that reaches the face is
reflected.

A cloud moving **out** through the face is let go instead: the ghost is not mirrored,
and the face acts as an outflow. The exception is face 3, the axis of an axisymmetric
case, which always mirrors.

## Axisymmetry (`200`)

A 2-D axisymmetric mesh is one layer of cells rotated about the $x$ axis; its two side
faces (5 and 6) carry `200`. The ghost is the mirror image of the interior cell: for a
flow without swirl, this is exactly the neighbouring wedge rotated into place. For IG
and AG, no mass crosses these faces, and the pressure on them supplies the hoop term of
the radial momentum. A pressureless MK cloud has no flux through them.

The axis (face 3) mirrors whether it carries `200` or `300`.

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

## Inlets (`401`–`403`) { #inlets }

An inlet prescribes a mass flux, a direction, a temperature and a particle radius.
The three codes differ in what is absolute and what is a ratio to the local gas:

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

## Chimera (`102`) { #chimera }

ATLAS BCB finds the cells of an overlapping block that cover each ghost layer, and
writes their volume weights, which add up to 1 per layer. ICE blends these donor cells
in conservative variables, so the interpolation conserves mass, momentum and energy.

ICE stops at setup if the weights of a layer add up to nearly zero: ATLAS found no
donor for it. Partial coverage is **not** caught, because ATLAS normalises the weights
over the donors it did find. Check `chimera.log` from the BCB run.

[Chimera Overset](../vv/chimera.md) shows the accuracy this reaches.

## Cut-overlap (`105`, `106`) { #cut-overlap }

An owner block H lies over part of a block G and cuts it. ATLAS BCB writes the cut file `INPUT/<prefix>cut.txt` beside
the BC file: which cells of G lie inside H (retired), which ones a face of H crosses (cut: only their open part, outside
H, is solved; one with less than half of its volume open steps together with a face neighbour as a group), and the
pieces, the parts of each `105` face of H inside each cut cell. ICE reads and checks the file at setup, and stops,
naming the file, the line or the record and the cell, on anything that does not fit the mesh or the BC file.

- The flux between the two blocks is one flux per piece, between H's cell and the cut cell (its group), at first
  order: what leaves one enters the other, so mass and momentum are conserved across the cut. A `106` face carries
  nothing of its own; a face of G that H covers whole carries nothing.
- The ghost cells of a `105` face are a weighted blend of G's donors, those of a `106` face of H's; a retired cell
  is filled from H in the same way, and takes no step of its own. The ghost cells that read a retired cell are filled
  again once it is.
- A cut cell steps on its open geometry: its open faces along the directions the mesh resolves and its pieces. A
  group has one residual over its volume, one step and one state for both of its cells.
- The solution file holds the class of each cell last (`cut_class`: 0 active, 1 cut, 2 retired); a restart reads and
  ignores it.
- A coupler reads and writes a group at its holder, per unit volume of the group (`cut_class`, `holder_of` and
  `cell_volume` of `ICE_Mod_Exchange`); a birth, absorption or removal at a retired cell or at the group's other
  cell stops ICE.

Such a mesh runs at first order only: `space-reconstruction = MUSCL` stops ICE at setup with `[ERROR] ICE:
space-reconstruction = MUSCL on a mesh with cut-overlap boundaries (105/106) is not supported by this version: use
first-order`. Implicit residual smoothing is off on it: `irs = true` stops ICE at setup with `[ERROR] ICE:
[ICE-Numerics] irs = true on a mesh with cut-overlap boundaries (105/106) is not supported by this version: set irs =
false`, and at the step after a reading of `input.ini` that sets it. It runs on one grid level and one MPI rank, and a
BC file may not hold both chimera (`102`) and cut-overlap records. On this version the cut region of a cut block may
not reach a connection or periodic face (`101`, `201`) of that block: such a record whose face the cut file lists, or
whose cell is retired on either side or on both, stops ICE at setup. So does a `106` record whose cell is neither cut
nor retired, and a BC file with one copy per family whose copies do not hold family 1's `105` and `106` records.
Chained pairs are not read either: a donor of a `106` record or of a retired cell that is a ghost cell of a cut or
retired cell (its block the cut block of another pair) stops ICE at setup, as ATLAS refuses that layout.

## Directions with a single cell

Faces 5 and 6 of a 2-D mesh, and faces 3 to 6 of a 1-D one, close a direction the mesh
does not resolve. When both faces of such a direction mirror the flow (`200`, `300` or
`301`), the velocity across them can grow from round-off on a thin layer until the run
fails. Since that component is zero anyway between two mirror planes, ICE sets it to
zero at setup, does not integrate it, and says so:

| Mesh | Faces | Not integrated (AG also) |
|---|---|---|
| 2-D plane | 5 and 6, each a plane normal to $z$ | $w$ ($P_{13}$, $P_{23}$) |
| 2-D axisymmetric wedge | 5 and 6 all `200`, symmetric about $z = 0$ | $w$, the swirl ($P_{13}$, $P_{23}$) |
| 1-D | 3 and 4, planes normal to $y$ | $v$ ($P_{12}$, $P_{23}$) |
| 1-D | 5 and 6 | $w$ ($P_{13}$, $P_{23}$) |

A wedge whose side faces carry another code, or that is not symmetric about $z = 0$,
stops the setup. Mirror faces that are not planes normal to their axis, or a mirror on
one side only, leave the component integrated, with a warning: give both faces the
same code.

??? note "The second ghost layer"
    `101` and `201` copy it from the neighbour, `102` blends its own donors. On `200`,
    `300`, `301` and inlet faces it follows the first layer's rule: the mirror image of
    the second interior cell, a copy of it, or the injected state again. `400` builds it
    by second-order extrapolation, $P_{g2} = 3P_{g1} - 3P_m + P_{m+1}$, which gives the
    second interior cell again. `0` leaves it unset, since no stencil reaches it.

## File names

All of ICE's input files carry the prefix `part-`. A coupled Hydra run gives each
phase its own prefix, through the `phase` key of `[ICE-Parameters]`.
