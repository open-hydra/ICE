# The Time Step

## The convective limit

For each cell ICE adds up the signal speeds of the directions the mesh resolves (three on a 3-D mesh, two on a 2-D
one, one on a 1-D one):

$$
\frac{1}{\Delta t_c} = \sum_{d=1}^{n_\mathrm{dir}} \Big(|\mathbf{u}\cdot\nabla\xi_d| + a_d\,|\nabla\xi_d|\Big).
$$

- $\nabla\xi_d$ is row $d$ of the cell's metric tensor: normal to the cell's faces of direction $d$, with modulus one
  over the width of the cell across them.
- $a_d$ is the closure's signal speed along that direction:

| Closure | $a_d$ |
|---|---|
| MK | 0: the step is set by convection alone |
| IG | $\sqrt{3P/\rho_p}$ |
| AG | $\sqrt{3P_{dd}/\rho_p}$, with $P_{dd}$ the tensor's component along the direction |

A cell with nothing to carry (an MK cell at rest) takes $10^5$ s.

The rule sums the direction limits rather than taking the smallest, because ICE does not split the scheme by
direction (W. Hundsdorfer, *Numerical solution of advection-diffusion-reaction equations*, CWI lecture notes, 2000,
sec. 9.3). It uses the width of the cell rather than its edge, which is longer on a skewed cell.

## The cell step

$$
\Delta t_i = \min\Big(\texttt{dt-max},\ \ \mathrm{CFL} \cdot \Delta t_c,\ \ \texttt{tau-factor}\cdot\tau_{p,i}\Big).
$$

- `dt-max` is a fixed ceiling. On a coarse mesh or in a slow flow it, rather than the CFL condition, sets the pace.
- A CFL ramp of $N$ iterations scales the CFL number by $\min(1, \text{iteration}/N)$.
- `tau-factor` follows the drops' relaxation time $\tau_p$, cell by cell (below).

## Stable CFL numbers

These are the von Neumann limits of the linearised MUSCL scheme with upwind fluxes (van Leer, van Albada and MC slopes,
in smooth flow):

| Scheme | Largest stable CFL |
|---|---|
| RK2 | 1 |
| RK3 | 1.17 (1.256 with first-order fluxes) |
| Euler | 1 with first-order fluxes; with MUSCL, the limiter's bound |

With Euler and MUSCL, the limited scheme stays TVD only up to the limiter's bound: 0.5 for van Leer on a uniform mesh,
and 1/2 on cells of different lengths ([Limiters](../spatial/limiters.md)). Above it ICE warns (with `irs = true`, an
information line instead) and goes on. Keep a margin
below these limits where limiters and shocks act.

## Why `dt-max` and `tau-factor`

The source terms are explicit, and the relaxation time $\tau_p$ does not appear in the CFL condition at all. Without a
further bound, nothing would stop the step from overshooting the relaxation.

The explicit relaxation is stable for:

| Exchange | Euler, RK2 | RK3 |
|---|---|---|
| velocity (every closure) | $\Delta t < 2\tau_p$ | $\Delta t < 2.51\tau_p$ |
| IG and AG dispersion, which relaxes twice as fast | $\Delta t < \tau_p$ | $\Delta t < 1.25\tau_p$ |

The default `tau-factor = 1` respects the first row; a coupled IG or AG run with RK2 wants `tau-factor = 0.5`.

`tau-factor` acts only in coupled runs, in cells that carry drops ($\rho_p > 10^{-6}$) with a finite $\tau_p$, and
`tau-factor = 0` switches it off. $\tau_p$ is the value of the previous step. At the first step of a run or of a grid
level no step has set it yet, so it is evaluated at the initial state, the value the step's first stage computes; a
$\tau_p$ a coupler restored from a restart is kept.

## Directions the mesh does not resolve

A direction with a single cell adds no transport to the step. Across it a cell has boundary faces only, and the only
motion there is a velocity component that is odd across a mirror face, such as $w$ in a 2-D layer of thickness
$\Delta z$, which decays as $dw/dt = -2a\,w/\Delta z$. No explicit scheme can follow that at the in-plane step, so where
those faces mirror the flow ICE sets the component to zero and does not integrate it
([Symmetry, Walls & Axisymmetry](../../../user/boundaries/symmetry-walls.md#directions-with-a-single-cell)).

The side faces of an axisymmetric wedge are not mirrors, and their flux, the cell's own state turned into each face,
has no such mode: the swirl $w$ of MK and IG is integrated (AG keeps it frozen on a wedge). Their flux turns the velocity in the $(y, z)$ plane instead, the
centrifugal and Coriolis terms $2\sin(\delta/2)\,(A/V)\,(\rho w^2, -\rho v w)$ rotating $(v, w)$ at the rate
$\lambda = 2\sin(\delta/2)\,|w|\,A/V = |w|/r$, with $A/V = |\nabla\xi_3|$ the inverse width of the cell across the
wedge. A cloud turning about the axis can have no speed along a resolved direction, so two terms in $|w|$ join the sum,

$$
\frac{1}{\Delta t_i} \mathrel{+}= |w| \Big( 2\sin\frac{\delta}{2}\,|\nabla\xi_3|
  + \sum_{d=1}^{2} \big|(\nabla\xi_d)_{yz}\big| \Big) :
$$

the first is $\lambda$, a turn of at most `cfl` radians per step (RK3 is stable on the imaginary axis up to
$|\lambda\Delta t| = \sqrt3$; Heun and forward Euler amplify a pure rotation by $(1 + (\lambda\Delta t)^4/4)^{1/2}$ and
$(1 + (\lambda\Delta t)^2)^{1/2}$ per step, as they do any undamped mode); the second counts the swirl as a speed along
each resolved direction, by the $(y, z)$ part of its normal, since the turn brings it onto that direction within the
step. Without the second a pure swirl takes a step of $r/|w|$ and its centrifugal velocity then crosses $r/\Delta r$
cells in it. Without swirl both are zero and the step is unchanged.

## Time-accurate or steady

| | Time-accurate | Steady |
|---|---|---|
| Step | the smallest $\Delta t_i$ over every cell, block, family and MPI rank, for all of them | each cell its own $\Delta t_i$ |
| Clock | advances by the step | none: the intermediate fields have no physical time |
| Use it when | the answer at a given time matters | only the converged field matters; it converges faster |

With `tau-factor`, a time-accurate step follows the smallest $\tau_p$ in the domain: a family of small or burning drops
slows the whole run.

## Burning and empty cells

The rule above does not see two things that change a cell, so ICE adds two more bounds.

- **A burning cell, in a steady coupled run**, steps at most half its bulk density over its burn rate. The burn per
  unit mass grows without bound as the drops burn down, and nothing else limits the step by it. A cell at or below
  $\rho_p = 10^{-6}$ that still holds drops also takes the `tau-factor` cap.
- **An empty cell that is about to fill** steps no further than what fills it. It fills from births in force (a steady
  run's generated mass, a coupler's births) or from a burning family's own cells emptying into it.
    - Steady: at most the family's smallest step over the cells it occupies and the cells the births fill, and the
      cell's own width at the family's largest speed.
    - Time-accurate: the global step at most the births' step in the empty cells they fill.

A family that nothing fills and that does not burn keeps the steps above, bit for bit.
