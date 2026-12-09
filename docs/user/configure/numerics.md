# Numerics

The scheme ICE advances the families with: time integration, step size, reconstruction, Riemann solver, residual
smoothing and grid levels. The keys are in `[ICE-Numerics]` and `[ICE-Multigrid]`; the methods are in
[Spatial Discretization](../../theory/numerics/spatial/index.md) and [Time Integration](../../theory/numerics/time/index.md).

| To get | Set | Default |
|---|---|---|
| a steady run | `time-accurate = false` | required |
| a higher-order time scheme | `time-scheme = RK2` or `RK3` | required |
| second order in space | `space-reconstruction = MUSCL` and a `flux-limiter` | required; limiter `none` |
| first order at shocks | `shock-detector = Jameson` | `none` |
| another flux | `riemann-solver = Rusanov` or `HLLE` | `Saurel` for MK, `Rusanov` for IG and AG |
| a larger stable CFL (steady) | `irs = true` | `false` |
| a coarse grid to start on | `levels = 2` in `[ICE-Multigrid]` | 1 |

## Time-accurate or steady

```mermaid
flowchart TD
    q{"Does the answer at a given<br/>time matter?"}
    ta["time-accurate = true<br/>one global step; the clock advances"]
    st["time-accurate = false<br/>each cell its own step; converges faster"]
    q -- yes --> ta
    q -- "no, only the converged field" --> st
    st --> extra["res-threshold stops it;<br/>irs and grid levels help"]
```

| | Time-accurate | Steady |
|---|---|---|
| Step | the smallest over every cell, block, family and MPI rank | each cell its own |
| Clock | advances by the step | none |
| Stops on | `iter-threshold`, `time-threshold` | those, and `res-threshold` ([Run Control](run-control.md#when-the-run-stops)) |
| Residual smoothing | refused | allowed |

Theory: [Time-accurate or steady](../../theory/numerics/time/time-step.md#time-accurate-or-steady).

## Reconstruction

| Key | Values (default) | Meaning |
|---|---|---|
| `space-reconstruction` | `first-order`, `MUSCL` (required) | the face states: the cell values, or limited linear slopes |
| `flux-limiter` | `minmod`, `vanalbada`, `vanleer`, `ospre`, `umist`, `osher`, `sweby`, `mc`, `koren`, `superbee`, `none` (`none`) | the slope limiter of `MUSCL` |
| `shock-detector` | `Jameson`, `none` (`none`) | back to first order where the density has a shock |

Theory: [Reconstruction](../../theory/numerics/spatial/reconstruction.md).

## Riemann solver

| `riemann-solver` | Applies to | Notes |
|---|---|---|
| `Saurel` | MK only (refused for IG and AG) | the default of MK |
| `Rusanov` | any closure | the default of IG and AG |
| `HLLE` | any closure with a signal speed | less dissipative on a contact, a Roe average per face |

Left empty, each family takes its closure's default. Theory: [Riemann solvers](../../theory/numerics/riemann.md).

## Tuning the run

The [time step](../advanced/time-step.md), [residual smoothing](../advanced/residual-smoothing.md) and
[grid levels](../advanced/grid-levels.md) are in [Advanced Setup](../advanced/index.md).
