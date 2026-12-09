# Grid Sequencing

Grid sequencing gives the fine grid a good initial guess cheaply. It is not a multigrid cycle: there is no transfer
from fine to coarse during the solve, and it does not speed up convergence on the fine grid itself.

1. Coarse grids halve every block dimension, so each block must be divisible by $2^{\texttt{levels}-1}$.
2. At set-up the initial solution is restricted onto every level, so that the coarsest one starts from the initial
   condition. The restriction is volume-weighted, in conserved variables, so it conserves mass.
3. The run starts on the coarsest level. Each level runs its own iterations.
4. The solution is then interpolated (trilinearly) onto the next finer grid, and the iteration count starts again.

- While a coarse level runs, it writes its own files, `field-level<n>` and `residuals-level<n>`, with that level's
  grid, fields, time and iteration count.
- A restart resumes on the level of the solution it reads ([Restarting](../../../user/restart.md)). The solution
  file is written on the finest level, so a restart from it does not run the coarse levels again.
- Each level is a complete grid with its own metrics, its own [boundary table](../../../user/advanced/grid-levels.md) and,
  under MPI, its own halo schedule. Block ownership is decided once on the fine grid and kept on every level.
