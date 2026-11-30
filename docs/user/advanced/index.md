# Advanced Setup

[Configure](../configure/index.md) says how to switch something on. These pages help to **choose** its value.

| Your situation | What to consider | Page |
|---|---|---|
| Not sure which `cfl` to use | The stability limit of each scheme and limiter | [Time Step](time-step.md) |
| A coupled run is unstable, or its step is very small | `tau-factor` and the relaxation time of the drops | [Time Step](time-step.md) |
| A steady run converges slowly | Implicit residual smoothing, and a larger `cfl` | [Residual Smoothing](residual-smoothing.md) |
| A steady run starts far from its solution | Starting on a coarser grid | [Grid Levels](grid-levels.md) |
| Which ranks and threads to use | The sockets, the blocks and the memory | [Parallel Execution](../parallel.md) |
