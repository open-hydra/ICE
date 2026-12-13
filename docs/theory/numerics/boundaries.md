# Boundary Faces

Boundary fluxes are built from the ghost values, so every boundary type (connection, chimera, symmetry,
extrapolation, inlet) reaches the flux loop through the same path. The ghost fill is described under
[Boundary Conditions](../../user/boundary-conditions.md).

**Axisymmetric wedge.** On the side faces the ghost is the neighbouring wedge, the cell turned about the axis by the
wedge angle. Without swirl, as ICE keeps a wedge, that is the cell's mirror image, so the flux carries no mass. For IG
and AG the pressure on those faces is the hoop term of the radial momentum; MK has no flux there.

**Connected blocks** (`101`, `201`). A face between two blocks has a record in each block, but its flux is computed
once and the other block takes its negative, so the two blocks exchange exactly the same mass, momentum and energy. The
block that computes it is the one on the low-index side when the face is the high face of one block and the low face of
the other, otherwise the first in (block, face, k, j, i) order. With MPI, the other block's rank sends its cell's
detector weight and gets the flux back, once per stage.

**Inlets.** An inlet injects its state at the boundary face, not at the ghost cell's centre: the reconstructions take
the length of an injecting ghost as zero, so the first cell's slope toward the inlet is the one-sided slope from the
face, and the scheme stays second order at the inlet. Where the particles leave through an inlet face, or its mass
flux is zero, the ghost is a copy or a mirror of the cell and keeps its length.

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

