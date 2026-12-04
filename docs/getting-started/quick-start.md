# Quick Start

This page runs one of the shipped cases, end to end, after a successful
[installation](installation.md).

## 1. Check the build

```bash
ls bin/ICE
```

## 2. Run a case

The cases under `test/` are complete: mesh, initial condition, boundary table,
`input.ini` and a `verify.py` that checks the result. The crossing-jets case with the
isotropic Gaussian closure is a good first one: it takes a few minutes on one thread.

```bash
cd test/Doisneau/IG
./ICE.sh solve
```

`ICE.sh` creates `OUTPUT/`, copies the current `bin/ICE` into the case, and runs it.
`-p N` gives it `N` OpenMP threads and `-m N` runs it on `N` MPI ranks:

```bash
./ICE.sh -p 4 solve
```

Running `bin/ICE` directly from the case directory works too, as long as `OUTPUT/`
exists.

## 3. Watch it run

```
 =========================================================================================
 Set-up
 =========================================================================================
 Domain
   Blocks                         1
   Cells                          10000
   Mesh type                      2-D, plane

 Boundary conditions
   Symmetry                       80
   Inflow                         20
   Extrapolation                  300

 Time and coupling
   Time step                      local: steady
   Gas                            not coupled
 =========================================================================================
 ...

ICE  | Iter =       10 | Global iter =       10 | Density residual = 0.234038E-01
```

The set-up says how the step is taken (local, so steady state) and how the phases are coupled: `not coupled`
because this case has no gas field. The progress line then
reports the density residual in steady-state mode, and the simulation time and step in
time-accurate mode; `shell-diter` sets how often it appears.

## 4. Check the result

```bash
python3 verify.py
```

The case compares its output against a stored reference and prints `PASS` or `FAIL`.
The whole suite runs from the build directory:

```bash
ctest --test-dir build -j 5 --output-on-failure
```

## 5. Look at the output

`OUTPUT/field.tec` holds the solution: node coordinates, then the primitive
variables of every family, cell-centred. Open it in Tecplot, or switch `sol-format` to
`vtk binary` in `input.ini` for ParaView and VisIt.

`OUTPUT/residual-history.dat` has one row per `res-diter` iterations, with the
iteration number, the time and the five residual norms (with several families, five more
per family follow: see [the residual history](../user/configure/output.md#the-residual-history)).

## Next steps

* **[Run a Case](../user/run-a-case.md)** — launching ICE, its report and its output.
* **[Case Directory](../user/case-directory.md)** — the files of a case.
* **[Configure](../user/configure/index.md)** — how to switch on every mode and model.
* **[Input Parameters](../user/reference/registry.md)** — every parameter, default and rule.
* **[Verification & Validation](../vv/index.md)** — what the shipped cases demonstrate.
