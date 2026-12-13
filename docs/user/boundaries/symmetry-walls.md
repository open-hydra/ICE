# Symmetry, Walls & Axisymmetry

## Symmetry and walls (`300`, `301`)

The ghost copies the interior cell with its velocity mirrored about the face (for AG,
the dispersion tensor too, $\mathsf{P}' = H\mathsf{P}H$ with
$H = I - 2\hat{\mathbf n}\hat{\mathbf n}^T$). A cloud that reaches a symmetry face
(`300`) is reflected: no drop crosses it, as the cloud on the other side of the plane would
send as many back. At the face itself the state beyond is the mirror image of the state
reconstructed on the cell's side, so that this holds on a face of any orientation, a turned
plane or each face of a curved wall alike, with the face's own normal
([Boundaries](../../theory/numerics/boundaries.md#mirror-faces)).

A dispersed-phase wall (`301`) lets a cloud moving **out** through it go instead: the
ghost is not mirrored, and the face acts as an outflow, the drops that reach the wall
leaving the domain. A cloud moving away from it is mirrored, so a `301` face never lets
drops in. On face 3 a `301` always mirrors.

Which code a face takes:

| Face | Code |
|---|---|
| A plane of symmetry of the flow, or a side of a closed box: the dispersed mass is conserved | `300` |
| A wall the drops hit and deposit on | `301` |
| An outer or far-field face meant as an outflow for the drops | `301` |

An extrapolation face (`400`) also lets the drops leave, but its ghost copies the interior
cell whatever the direction: a cloud moving away from it draws drops in through it
([Extrapolation](inlets-extrapolation.md#extrapolation-400)).

**Limit.** A pressureless (MK) cloud that reaches a `300` face piles up against it: no
mass crosses the face, and the drops collect in the row of cells next to it, still moving
toward it, as MK has no pressure to turn them back. An IG or AG cloud is turned back by
its pressure, as a reflected shock.

## Axisymmetry (`200`)

A 2-D axisymmetric mesh is one layer of cells rotated about the $x$ axis; its two side
faces (5 and 6) carry `200`. The ghost is the neighbouring wedge of the full revolution:
the interior cell turned about the $x$ axis by the wedge angle, backwards beyond face 5
and forwards beyond face 6. The velocity turns as a vector, the AG tensor as
$R\,\mathsf{P}\,R^T$, and the second ghost layer is the cell turned by twice the angle.
This is exact with or without swirl, where a mirror would flip the azimuthal velocity.

The swirl of an MK or IG family is integrated: the azimuthal velocity $w$ is carried like
every other component, as MOSE does for the gas. An AG family keeps its swirl frozen: $w$,
$P_{13}$ and $P_{23}$ are set to zero at set-up and not integrated, whatever the initial
state or the gas, and the set-up warns. ICE keeps the AG tensor realisable only through its
diagonal in the frame of the mesh; an AG cloud turning about the axis ended with tensors
that are not (a negative eigenvalue in half the cells of a ring in solid-body rotation).

The flux through a side face takes the cell's own state on both sides of the face, turned
into the face's frame, as MOSE does, not a Riemann problem between the cell and its ghost.
What enters through one side face then leaves through the other: no mass, energy or number
of drops crosses them, exactly, whatever the flow. The difference of the two faces'
momentum fluxes is the hoop force of the pressure (IG, AG) and, with swirl, the
centrifugal and Coriolis terms; a pressureless MK cloud without swirl has no flux through
them. A cloud turning about the axis moves along no direction the mesh resolves, so the
time step also follows its turning rate, $\Delta t \le$ `cfl` $\, r/|w|$
([Time step](../../theory/numerics/time/time-step.md#directions-the-mesh-does-not-resolve)).

### Periodic sectors (3-D)

A 3-D block whose two $k$ faces carry `200` is a sector of the full revolution about the
$x$ axis, periodic in itself: beyond each end lies the other end, turned by the sector's
angle. Its node plane $k = n_k$ must be its plane $k = 0$ turned about the $x$ axis, node
for node, and both $k$ faces must carry `200` on every cell; otherwise the set-up stops,
since `200` is no mirror on the $k$ faces of a 3-D block. A full revolution (360 degrees)
is a sector too, and so is a block one cell wide in $k$ in a 3-D mesh of several
blocks (a mesh whose blocks are all one cell wide in $k$ is 2-D: the axisymmetric wedge
above). The set-up says so for each sector block:

```
 [INFO] [ICE::setup_sectors] block 1: a periodic sector of 45.000000 deg about x (200 on its k faces), over 16 cells: beyond each end the other end, turned
```

The ghosts of each end are the cells at the other end, turned; what leaves through one end
enters through the other, exactly, its momentum turned. Across $k$, the states are
reconstructed in each cell's cylindrical components, so a flow that does not vary about the
axis has the same state on both sides of every $k$ face and the sector gives the result of
the one-cell wedge. The swirl is integrated, for MK and IG. Not served, and refused: a
sector made of several blocks in $\theta$ (each would carry `200` on one $k$ face only),
and an AG family on a sector. ICE keeps the AG tensor realisable only through its diagonal
in the frame of the mesh, and the cells of a sector lie at different azimuths, where the
radial and azimuthal components are not the Cartesian ones: a cloud moving out along $r$
alone drove the radial component $P_{rr}$ below zero on its flank and stopped. AG runs on
the 2-D wedge, its swirl frozen. A block sits whole on one MPI rank, so its two ends are
always on the same rank.

Elsewhere `200` mirrors the cell, as `300` does: on the axis (face 3, which mirrors whether
it carries `200` or `300`), on the other $i$ and $j$ faces, and on a plane mesh. The
set-up's boundary summary names the rule of each face.

## Directions with a single cell

Faces 5 and 6 of a 2-D mesh, and faces 3 to 6 of a 1-D one, close a direction the mesh
does not resolve. When both faces of such a direction mirror the flow (`200`, `300` or
`301`), the velocity across them can grow from round-off on a thin layer until the run
fails. Since that component is zero anyway between two mirror planes, ICE sets it to
zero at setup, does not integrate it, and says so:

| Mesh | Faces | Not integrated (AG also) |
|---|---|---|
| 2-D plane | 5 and 6, each a plane normal to $z$ | $w$ ($P_{13}$, $P_{23}$) |
| 1-D | 3 and 4, planes normal to $y$ | $v$ ($P_{12}$, $P_{23}$) |
| 1-D | 5 and 6 | $w$ ($P_{13}$, $P_{23}$) |

The side faces of an axisymmetric wedge are no mirrors but the neighbouring wedges, and
their flux has no such mode: there the swirl of MK and IG is integrated, that of AG frozen
([Axisymmetry](#axisymmetry-200)).
A wedge whose side faces carry another code, or that is not symmetric about $z = 0$,
stops the setup. Mirror faces that are not planes normal to their axis, or a mirror on
one side only, leave the component integrated, with a warning: give both faces the
same code.
