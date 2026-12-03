# Run Control

How a run starts and when it stops. The keys are in `[ICE-Parameters]`.

## When the run stops

The run stops at the first of three thresholds, in `[ICE-Parameters]`:

| Key | Stops when | Default |
|---|---|---|
| `iter-threshold` | the iterations reach it | never, in practice |
| `time-threshold` | the simulation time reaches it | never, in practice |
| `res-threshold` | the density residual has fallen by this factor (steady runs only) | $10^{-10}$ |

A steady run with no threshold set stops on the residual; `res-threshold = 0` switches that test off. A time-accurate
run ignores it: the change of one time step says nothing about convergence.

`res-threshold` is **relative**: it compares the density residual (column 3 of the
[residual history](output.md#the-residual-history)) with the first non-zero one, on the finest grid. The same flow
therefore stops at the same iteration whatever its loading. The first *non-zero* residual is the reference because a
cloud at rest that the gas starts moving may not change at its first step.

- A steady restart takes back the reference of the run it continues ([Details & Limits](../restart-details.md)).
- A `res-threshold` switched on while the run goes on (from 0, see [Runtime Changes](runtime-changes.md)) measures from the first non-zero residual
  after it.
- A residual that first rises and then falls is compared with the first one, not with its peak.

With [grid levels](../advanced/grid-levels.md), each level also stops at its own `level<n>-iter`.

## New run or restart

| Key | Value | Effect |
|---|---|---|
| `newrun` | `true` (default) | start from `INPUT/ic.tec` |
| | `false` | continue from `OUTPUT/field.*`, the last solution written |

What a restart keeps and what it may change is in [Details & Limits](../restart-details.md).
