# Restart

A restart continues a run from a solution it wrote. A new run starts from the initial condition instead
([New run or restart](configure/run-control.md#new-run-or-restart)).

## How to restart

Set `newrun = false` in `[ICE-Parameters]`. ICE then:

- reads its initial state from the solution, `OUTPUT/field.*`, in the format of
  `sol-format` (not `ic-format`);
- goes on from the time of that solution;
- appends to the residual history and to the probe files.

## Numbered solutions

With `sol-overwrite = false`, rename the solution you want to
restart from to `field`. If no `field` exists (the run stopped before its
last write), the restart reads the last numbered one.

What a restart keeps, and when it stops, is in [Details & Limits](restart-details.md).
