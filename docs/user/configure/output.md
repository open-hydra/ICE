# Output & Probes

What ICE writes in `OUTPUT/`, and how often. The keys of the files are in `[ICE-IO]`.

## Formats and frequencies

In `[ICE-IO]`:

| Key | Default | Meaning |
|---|---|---|
| `ic-format` | `tecplot ascii` | the format of the initial state and of the gas field: `tecplot ascii`, `tecplot binary`, `vtk ascii`, `vtk binary`, `vtk raw` |
| `sol-format` | `tecplot ascii` | the format of the solution, also read back on restart |
| `sol-diter`, `sol-dtime` | never | write the solution every that many iterations, or that much time |
| `sol-overwrite` | `true` | one solution file, overwritten; `false` numbers each one |
| `shell-diter` | 10 | print a progress line every that many iterations |
| `res-diter` | 10 | append to the residual history every that many iterations |
| `timers` | `false` | report the cost of each iteration, split into sources, fluxes, halo and collectives |
| `atomic-output` | `true` | how a file replaces the previous one: `true`, `nosync` or `false` ([below](#how-a-file-is-replaced)) |

[Probes](#probes) write single cells at their own frequency.

## The solution files

`ic-format` sets the format of the initial state, `sol-format` that of the solution.
They are independent: a case can start from Tecplot ASCII and write VTK.

| Value | Solution file |
|---|---|
| `tecplot ascii` | `OUTPUT/field.tec` |
| `tecplot binary` | `OUTPUT/field.szplt`; needs a build with TecIO (`-DUSE_TECIO=ON`) |
| `vtk ascii`, `vtk binary`, `vtk raw` | `OUTPUT/field.vtm`, with one `.vts` file per block in `OUTPUT/vtk/` |

The file holds the node coordinates, then the variables of every family at the cell
centres: `rho_p1`, `u_p1`, …, `n_p1`, then `rho_p2`, and so on (the list of each
closure is in [Initial Conditions](../initial-conditions.md#variable-order)). The ASCII
formats write 17 significant digits, so a value read back is the value written.

`sol-diter` and `sol-dtime` set how often the solution is written. By default each
write replaces the previous file; with `sol-overwrite = false` the files are numbered
instead.

The file also records the simulation time and the counters a restart needs. In
steady-state mode the time is replaced by the iteration count, as a negative number.

## How a file is replaced

A solution or diagnostic file is never seen half written. With `atomic-output = true`,
the default, ICE writes it under a temporary name, `OUTPUT/field.part.tec` for
`OUTPUT/field.tec`, forces it to the disk and renames it over the previous file: a copy
or a reader that opens the file during the write, a run killed during it, a full disk or
a crash of the machine finds the previous file or the new one, complete. The VTK block
files go in two sets in turn, `OUTPUT/vtk/fieldBlock1.vts` and
`OUTPUT/vtk/fieldBlock1.b.vts`: the set the `.vtm` does not list is written first, then
the `.vtm` is replaced, then the old set is removed. Open a solution through its `.vtm`,
not through a block file name.

| `atomic-output` | The write |
|---|---|
| `true` | temporary file, forced to the disk, renamed over the previous one |
| `nosync` | the same without forcing it to the disk: only a crash of the machine may leave a file whose data had not reached the disk |
| `false` | the file is written in its place: no room for a second copy is needed, and an interrupted write leaves it broken |

A write that fails (a full disk, a directory that cannot be written) does not stop the
run: ICE prints `[WARNING] OUTPUT/field.tec was not written (status N)`, the previous
file stays and the run goes on, up to three solutions in a row ([below](#when-the-disk-is-full)). The temporary files that a killed run leaves are
removed at the start of the next run and at the normal end of a run.

In a coupled run, a solver whose input does not give `atomic-output` takes the value of
the coupler.

### When the disk is full

- **A solution that cannot be written** is a warning and the run goes on: the solution is still
  in memory, and the next output may find space. The third solution output in a row that is not
  written stops the run with an error, every MPI rank together. The diagnostic file does not
  count, and the output at the end of a run stops nothing.
- **A row of `residual-history.dat` or of a probe file that cannot be written** is lost with a
  warning, and the run goes on. The file keeps whole rows only. ICE prints how many rows were
  lost when it writes the next one, and at the end of the run.

With ORION 2.3.0 and gfortran, a text Tecplot or a vtk file cut by a full disk can pass for a
whole one: it is then neither a warning nor counted. A run built with ifx stops when the file
that takes its standard output is on the full disk.

## The residual history

`OUTPUT/residual-history.dat` gets a row every `res-diter` iterations, and one at
the last iteration. A row holds:

1. the global iteration;
2. the time;
3. to 7. the residuals of the density, the three velocity components and the
   temperature: the L2 norm, over the cells, of their change in one iteration.

With several families, five more columns follow for each family alone, so a row has
$2 + 5\,(1 + n_f)$ values. `res-threshold` reads column 3, the density residual of the
whole domain ([Stopping conditions](run-control.md#when-the-run-stops)).

`shell-diter` sets how often the progress line is printed on screen.

## Probes

A probe writes the history of a few variables at one point to `OUTPUT/<name>.txt`.
Name it in `[ICE-Probes]`, then give it a section of its own:

```ini
[ICE-Probes]
probe1 = centreline

[centreline]
variables = rho_p1 u_p1 T_p1
position  = 0.5 0.0 0.0
dtime     = 1e-4
```

| Key | Meaning |
|---|---|
| `position` | Physical coordinates: the probe takes the cell whose centre is nearest, over every block |
| `index-position` | `b i j k` instead: a block and the cell indices; a cell outside the mesh stops the run |
| `diter` | A row every that many global iterations, on the finest grid level |
| `dtime` | A row at the first step at or past each multiple of `dtime`, with the time in the first column |
| `variables` | The names of the solution file, as many as you like |

The variables of family `n` are those of the solution files: `rho_p<n>`, `u_p<n>`,
`v_p<n>`, `w_p<n>`, `T_p<n>`, `n_p<n>`, the pressure `P_p<n>` of an IG family, the
tensor `P11_p<n>` … `P33_p<n>` of an AG family, and `f_p<n>`, `chi_p<n>` of a
solidifying family. The same names without the `p` (`rho_<n>`, `P11_<n>`) work too.
`Ts_p<n>` gives the surface temperature of the drops, which differs from `T_p<n>` only
with `liquid-conduction = P2T` or while `boiling = ZGR` boils. Any other name stops
the run at setup.

A new run replaces the probe files. A restart appends to them, and creates those of
probes added since.
