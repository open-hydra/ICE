# Numerics

ICE solves its equations by a cell-centred finite-volume method on multi-block structured grids, with an explicit
Runge-Kutta scheme in time.

| Topic | What it covers | Pages |
|---|---|---|
| Space | the cell geometry and ghost layers, the reconstruction of the face states, the limiters, the shock detector | [Finite Volumes](spatial/index.md), [Reconstruction](spatial/reconstruction.md), [Limiters](spatial/limiters.md), [Shock Detector](spatial/shock-detector.md) |
| Fluxes | the Riemann solvers, the boundary faces and the inlets' acceleration length | [Riemann Solvers](riemann.md), [Boundary Faces](boundaries.md) |
| Time | the Runge-Kutta stages, the time step, residual smoothing, grid sequencing | [Runge-Kutta Schemes](time/index.md), [The Time Step](time/time-step.md), [Residual Smoothing](time/residual-smoothing.md), [Grid Sequencing](time/grid-sequencing.md) |

How ICE takes a step together with a gas solver is under [Coupling with the Gas](../physics/coupling.md).
