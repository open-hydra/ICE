# Reconstruction

The left and right states at a face come from a piecewise-linear reconstruction of the
**primitive** variables, limited component by component:

$$
\mathbf{P}_L = \mathbf{P}_i + \beta\,\phi(s_{i}, s_{i-1})\,\delta_L, \qquad
\mathbf{P}_R = \mathbf{P}_{i+1} - \beta\,\phi(s_{i+1}, s_{i})\,\delta_R,
$$

where $s$ are the one-sided slopes on the non-uniform mesh, $\phi$ the limiter and $\beta$ the shock-detector weight described below.

## Slopes on cells of different lengths

The limited slopes are bounded so that the value of a cell at each of its faces lies between the value of the cell and
that of the neighbour across that face, on a line of cells of any lengths: the change over half the cell is at most the
jump to each neighbour (Berger, Aftosmis and Murman, AIAA Paper 2005-0490, eq. 19). With $\phi = \psi(r)\,x$ and
$r = y/x$ (see [Limiters](limiters.md)), the limiter takes, for $r > 0$,

$$
\psi \le \frac{\Delta l_x}{\delta}, \qquad \psi \le r\,\frac{\Delta l_y}{\delta},
$$

where $\Delta l_x$ and $\Delta l_y$ are the distances between the cell centres across which the slopes $x$ and $y$ are
taken, and $\delta$ is half the length of the cell. A few consequences:

- On a line of equal cells the bounds are $\psi \le 2$ and $\psi \le 2r$, the edges of Sweby's TVD region, which no
  limiter of the table exceeds: the slope is the limiter's own, bit for bit.
- For data linear along the line $r = 1$, where no bound acts.
- The two faces of a cell take the same slope.
- Next to an inlet whose state sits on the face, that state is half a cell away, and the bound there is $\psi \le r$.
- Minmod never reaches the bounds. Van Albada and OSPRE are not zero at $r < 0$, where the bounds do not apply.

## Next to an empty cell

A side whose three cells include an empty one (a density at or below $10^{-6}$ kg/m³) is
first order: $\mathbf{P}_L$ is then $\mathbf{P}_i$, and $\mathbf{P}_R$ is $\mathbf{P}_{i+1}$.
Each side looks at its own three cells — $i-1$, $i$, $i+1$ for $\mathbf{P}_L$ and $i$, $i+1$,
$i+2$ for $\mathbf{P}_R$ — so the two sides of a face fall back as their mirror images do, and
a symmetric flow stays symmetric to round-off.

## Solidifying families

A family of a solidifying material reconstructs its liquid-branch temperature $T_\ell = e/c_l$ instead of $T_p$,
because $T_\ell$ is continuous where the content nucleates. Each face then takes its $T_p$ and $f$ from its $T_\ell$
and $\chi$, by the rule of a cell ([Solidification](../../physics/solidification.md#liquid-plateau-or-solid)). A liquid face is unchanged, and a
cold solid, whose $T_\ell$ is negative, gets its physical temperature back.
