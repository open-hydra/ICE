# Runtime Changes

With `ini-diter` set, ICE reads `input.ini` again every that many iterations:

- the thresholds and the output frequencies take effect at once. A threshold lowered below the iterations already
  done ends the run (or the grid level) at the next iteration;
- what is set up once does not change: the mesh, the scheme, and the materials with their properties, models and tables.
  `irs = true` in a time-accurate run is ignored, with a warning.

An error in the new file — a value that breaks its rule, a changed `levels` or `closure`, `riemann-solver = Saurel`
with an IG or AG family, a file that cannot be read, is saved half-written or holds no key — is handled as `ini-error` says:

| `ini-error` | What happens |
|---|---|
| `warn` (default) | ICE warns, with the iteration and the error, and keeps **all** its previous settings, including the keys the new file had right. Keys that go together, such as `cfl` and `dt-max`, never change one without the other. |
| `stop` | The run stops with the error and exit code 1. |

The value of `ini-error` in force when the reading starts decides. At setup, every error stops the run.
