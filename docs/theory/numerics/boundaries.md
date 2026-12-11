# Boundary Faces

Boundary fluxes are built from the ghost values, so every boundary type (connection, chimera, symmetry,
extrapolation, inlet) reaches the flux loop through the same path. The ghost fill is described under
[Boundary Conditions](../../user/boundary-conditions.md).

**Axisymmetric wedge.** On the side faces the ghost is the neighbouring wedge, the cell turned about the axis by the
wedge angle. The flux of a side face is not built from it: the neighbouring wedge being the cell turned, the face has
the cell's own state on both sides, and its flux is the physical flux $\mathbf{G}$ of that state through the plane
$z = 0$ (normal velocity $w$), turned by $\mp\delta/2$ onto faces 5 and 6 (as MOSE does). The two faces' fluxes of the
mass, the energy, the number and every other component the turn leaves alone are equal and cancel, so they are left
out and no mass crosses the faces, exactly; the difference of their $y$ and $z$ momentum (with AG the tensor components
the turn mixes) is the hoop force of the pressure, $2\sin(\delta/2)\,P A$ along $y$, and with swirl the centrifugal
and Coriolis terms $2\sin(\delta/2)\,A\,(\rho w^2, -\rho v w)$. MK without swirl has $\mathbf{G} = 0$. The swirl is
integrated for MK and IG; an AG family keeps $w$, $P_{13}$ and $P_{23}$ at zero on a wedge (setup_freeze), its tensor
being kept realisable only through its diagonal in the frame of the mesh, which a turning cloud does not respect. A
MUSCL reconstruction across the turned ghosts, component by component in the frame of the mesh, made the two faces
differ and lost mass at $O(\delta^2)$ whenever the flow moved off the axis (the fast test `WedgeMass`).

**Periodic sector.** A 3-D block whose $k$ faces carry `200` is a sector of angle $\Theta$, its plane $k = n_k$
the plane $k = 0$ turned about the $x$ axis by $\Theta$. Each end is a connection to the other: the ghosts of face 5
are the cells $n_k$ and $n_k - 1$ of the same column turned by $-\Theta$, those of face 6 the cells 1 and 2 turned by
$+\Theta$ (the velocity as a vector, the AG tensor as $R\,\mathsf{P}\,R^T$). The flux of the seam is computed once,
by the record of face 6, and face 5 takes it turned by $-\Theta$ and with its sign changed: the mass and every
component the turn leaves alone cross the seam exactly, the momentum turned. Across $k$, in the block and over the
seam, the four states of a face's stencil are turned by minus the azimuths $\theta_c$ of their cells (their cylindrical
components), reconstructed, and the two states of the face turned by the face's azimuth $\theta_f$ before the Riemann
solver: a flow that does not vary about the axis has the same cylindrical components in every cell, no slope, and the
same state on both sides of every $k$ face, the physical flux of that state, as on the one-cell wedge. Its ghosts'
lengths across $k$ are those of the cells they copy. The $i$ and $j$ faces reconstruct in the frame of the mesh, as
everywhere: the component-wise limiter is not invariant under a turn, so the same flow on a sector turned by a rigid
angle differs at the level of the scheme's truncation (a blob on a 45-degree sector, turned by 45 degrees: $10^{-5}$
of its peak after 300 steps). MK and IG are served; an AG family on a sector stops the set-up (setup_sectors): ICE's
checks and floors of the AG tensor read its diagonal in the frame of the mesh, which is not invariant under the turn
from one cell of the sector to the next, and a radial outflow alone drove $P_{rr}$ below zero off azimuth 0. The fast
test `SectorPeriodic`, the unit test `SectorFillUnit`.

**Connected blocks** (`101`, `201`). A face between two blocks has a record in each block, but its flux is computed
once and the other block takes its negative, so the two blocks exchange exactly the same mass, momentum and energy. The
block that computes it is the one on the low-index side when the face is the high face of one block and the low face of
the other, otherwise the first in (block, face, k, j, i) order. With MPI, the other block's rank sends its cell's
detector weight and gets the flux back, once per stage.

**Mirror faces.**{ #mirror-faces } At a face whose ghosts are the cell mirrored (`300`, `200` off a wedge's side faces, `301` where
the drops do not leave and on face 3, an inlet with no mass flux), the state on the ghost's side of the face is the
mirror image of the state reconstructed on the cell's side, about the face's normal $\hat{\mathbf n}$: the velocity
$\mathbf u - 2(\mathbf u\cdot\hat{\mathbf n})\hat{\mathbf n}$, the AG tensor $H\mathsf PH$, the scalars kept. The
ghosts' own reconstruction is not used there: each of the two reconstructions is limited component by component in
the frame of the mesh, so they are mirror images only on a face along $x$, $y$ or $z$, and on a turned face their
normal velocities did not cancel and drops crossed it (a cloud driven obliquely into a wall turned by 30 degrees lost
1.2e-3 of its mass with MK, 5.0e-4 with IG; head-on into a face at 22.5 degrees, 3.8e-2 with MK). The Riemann solver
then sees a reflection, and gives the wall's momentum flux (with AG the tensor's); of the rest, which the mirror
leaves alone and the solver gives as round-off, nothing crosses: those components of the flux are set to zero.
Saurel's MK flux upwinds on the mean normal velocity of the two states, zero up to round-off: an MK cloud piles up
against the face. Each face of a curved wall takes its own normal. The fast test `MirrorTurned`.

**Inlets.** An inlet injects its state at the boundary face, not at the ghost cell's centre: the reconstructions take
the length of an injecting ghost as zero, so the first cell's slope toward the inlet is the one-sided slope from the
face, and the scheme stays second order at the inlet. Where the particles leave through an inlet face, or its mass
flux is zero, the ghost is a copy or a mirror of the cell and keeps its length.

**Cut-overlap** (`105`, `106`). An owner block H that lies over part of a block G and cuts it
([Connections & Chimera](../../user/boundaries/connections.md#cut-overlap)) meets G through its pieces, the parts of its
`105` faces inside G's cut cells: one flux per piece, between H's cell and the cut cell, which one block loses and the
other gains, so mass and momentum are conserved across the cut. A cut cell is solved on its open part, through its open
faces and its pieces; one open less than half steps with a face neighbour as one group. G's cells inside H are retired:
filled from H's cells, they take no step and no exchange. The ghost cells of a `105` face are a weighted blend of G's
cells, those of a `106` face of H's. At second order the cells of G next to the cut take their state at a face or a
piece from a weighted least-squares gradient over the cells around them, limited so that no value there leaves the range
of those cells; a ghost cell it reads stands where its state belongs: one that mirrors or copies its cell at the image
of the cell's position across the face, an injected state on the face, as for the reconstructions above. H's cell takes
its state at a piece from its own MUSCL slopes.

**Unphysical states.** A reconstructed state that is unphysical has its slopes halved until it is not. If it is still
unphysical at first order (a ghost that nothing filled, a NaN in the stencil), ICE prints the stencil and stops with a
non-zero status.

## Acceleration length

An inlet `411` or `413` gives an acceleration length $\delta$ instead of the speed ratio $k_V$ of a `401` or `403`
([Inlets](../../user/boundaries/inlets-extrapolation.md#acceleration-length)). The particles are taken as released at
rest at the face and accelerated by the drag of the run, alone, in a gas at the constant speed $U$ of the cell. Their
speed ratio $K$ to the gas is the one they reach at the distance $\delta$:

$$
\frac{dv}{dt} = \frac{U - v}{\tau(U - v)}, \qquad v(0) = 0, \qquad K = \frac{v}{U} \text{ where } x = \delta.
$$

$\tau$ is the relaxation time of the [drag](../physics/exchange/drag.md) at the slip $U - v$, with the record's radius,
the material density at the inlet temperature and the temperature ratio $T_p/T_g$ of the injection.

**How it is integrated.** With $v = U(1 - e^{-W})$ the distance travelled obeys

$$
\frac{dx}{dW} = U\,(1 - e^{-W})\,\tau\big(U e^{-W}\big), \qquad x(0) = 0.
$$

ICE integrates it by Simpson's rule on panels of 0.05 in $W$, and bisects the panel where $x$ reaches $\delta$
(60 steps); then $K = 1 - e^{-W}$. Past $W = 40$ the particle has reached the gas speed, and $K = 1$. IGLOO computes
the same ratio, with the same algorithm, for each parcel.

**Stokes drag.** With $\tau$ constant the integral is closed:

$$
-\ln(1 - K) - K = \frac{\delta}{U\tau}.
$$

**Mass flux.** A `411` divides its density by $K$ as it multiplies the speed by it, so its mass flux is that of the
`401`; a `413` divides its $g_p$ by the injected speed, as a `403` does.

