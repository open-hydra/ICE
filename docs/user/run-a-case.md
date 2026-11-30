# Run a Case

From a prepared [case directory](case-directory.md) to its results.

## 1. Check the case

The case needs `input.ini`, `INPUT/ic.tec`, `INPUT/bc.txt` and an `OUTPUT/` directory. The other files depend on the
materials and the models: see [the files of `INPUT/`](case-directory.md#the-files-of-input).

## 2. Launch ICE

```bash
cd my_case
mkdir -p OUTPUT
/path/to/bin/ICE
```

With OpenMP threads:

```bash
export OMP_NUM_THREADS=8
/path/to/bin/ICE
```

With MPI ranks (a build with `--use-mpi`), with or without threads inside each rank:

```bash
export OMP_NUM_THREADS=4
mpirun -np 2 /path/to/bin/ICE
```

Each shipped case has an `ICE.sh` script that does all of this:
`./ICE.sh -m 2 -p 4 solve` runs two ranks of four threads. It also copies `bin/ICE`
into the case when the build is newer, so the case always runs the current build.

[Parallel Execution](parallel.md) explains how to choose ranks and threads.

## 3. Check the startup report

Before the first iteration, ICE prints what it is about to do. Compare it with what you meant, above all before a long
run: [The startup report](log.md#the-startup-report).

## 4. Find the output

| File of `OUTPUT/` | Holds | More |
|---|---|---|
| `field.*` | the solution, also read by a restart | [The solution files](configure/output.md#the-solution-files) |
| `residual-history.dat` | the residuals | [The residual history](configure/output.md#the-residual-history) |
| `<probe>.txt` | the history of a probe | [Probes](configure/output.md#probes) |

`sol-diter` or `sol-dtime` writes the solution during the run, so that it can be
[restarted](restart.md).
