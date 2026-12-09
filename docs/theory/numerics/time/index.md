# Runge-Kutta Schemes

ICE advances the state with an explicit Runge-Kutta scheme. Each cell takes the largest step its flow, its sources
and its mesh allow; a time-accurate run then uses the smallest of them everywhere, a steady run lets each cell keep its
own.

Each stage is written in the low-storage form

$$
\mathbf{U}^{(k)} = \mathbf{U}^n + c_k\Big(\mathbf{U}^{(k-1)} - \mathbf{U}^n
                    + \Delta t\,\mathcal{R}\big(\mathbf{U}^{(k-1)}\big)\Big),
\qquad \mathbf{U}^{(0)} = \mathbf{U}^n,
$$

with

| Scheme | `time-scheme` | $c_1, c_2, c_3$ |
|---|---|---|
| Forward Euler | `euler` | 1 |
| SSP-RK2 (Heun) | `RK2` | 1, 1/2 |
| SSP-RK3 (Shu-Osher) | `RK3` | 1, 1/4, 2/3 |

Expanding the last row gives the familiar Shu-Osher form
$\mathbf{U}^{(2)} = \tfrac34\mathbf{U}^n + \tfrac14(\mathbf{U}^{(1)} + \Delta t \mathcal R^{(1)})$,
$\mathbf{U}^{n+1} = \tfrac13\mathbf{U}^n + \tfrac23(\mathbf{U}^{(2)} + \Delta t \mathcal R^{(2)})$.
The measured orders of these schemes, on a problem with an exact solution, are in
[Drag and Heat](../../../vv/verification/exchange.md#a-relaxation-under-stokes-drag).

## One stage

Every stage is a full pass:

1. the sources;
2. the ghost cells, with the MPI exchange;
3. the shock-detector weights;
4. the boundary fluxes, then the interior fluxes;
5. the residual, and its smoothing if switched on;
6. the update.

The update is done in conservative variables: the primitives are converted, updated and converted back.

## Empty and invalid cells

Converting back, ICE floors a density below $10^{-25}$. The density, velocity, temperature, number density and the
pressure (IG) or the diagonal of the tensor (AG) are set to $10^{-25}$; the off-diagonal terms, and the fractions $f$
and $\chi$ of a solidifying family, to 0.

| Density after the update | What ICE does |
|---|---|
| between 0 and $10^{-25}$ | floors it, silently |
| negative | floors it and counts it: the first one is reported with its family, block, cell, stage, level and iteration, then the count at every progress line and at the end of the run (a cell counts once per stage) |
| NaN or infinite (any variable) | stops the run |

## Source terms

Drag, convective and radiative heat, evaporation and combustion are evaluated **explicitly**, once per Runge-Kutta
stage, from the current primitive state, and added to the residual before it is integrated. There is no
point-implicit or operator-split treatment, which is why the time step is bounded by the relaxation time
([Time Integration](time-step.md#why-dt-max-and-tau-factor)).
