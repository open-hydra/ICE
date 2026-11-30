# Time Step

| Key | Default | Meaning |
|---|---|---|
| `time-scheme` | required | `euler`, `RK2`, `RK3` |
| `cfl` | required | the Courant number of the signal speeds **summed over the directions** |
| `dt-max` | 1e-4 | a ceiling on the step [s], after the CFL factor |
| `tau-factor` | 1 | a ceiling as a multiple of the drops' relaxation time, coupled runs only (0: off) |

The largest stable `cfl`:

| `time-scheme` | `cfl` up to |
|---|---|
| `RK2` | 1 |
| `RK3` | 1.17 (1.256 with first-order reconstruction) |
| `euler` | 1 with first-order reconstruction; with `MUSCL`, the limiter's bound (below) |

With `euler` and `MUSCL` the bound is 0.5 for `vanleer`, `mc`, `superbee`, `koren`, `umist` and `ospre`; 0.586 for
`vanalbada`; 0.571 for `sweby` and `osher`; 0.667 for `minmod`. Above it ICE warns. Keep a margin where shocks and
limiters act, for example `cfl = 0.8` with `RK2`.

`tau-factor = 1` keeps the velocity relaxation stable; a coupled IG or AG run with `RK2` wants `tau-factor = 0.5`, as
the dispersion relaxes twice as fast. In a time-accurate run the step follows the smallest relaxation time in the
domain, so a family of small or burning drops slows the whole run.
Theory: [The time step](../../theory/time-integration.md#the-time-step).
