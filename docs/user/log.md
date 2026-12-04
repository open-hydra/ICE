# Log & Timing

What ICE prints at the start, and how to time its iterations.

## The startup report

Before the first iteration, ICE prints what it is about to do, in three sections: the set-up, the physical model and
the numerical scheme. For a coupled run with evaporation:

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
   Time step                      global: time-accurate
   Gas                            one-way coupled
 =========================================================================================

 =========================================================================================
 Physical model
 =========================================================================================
 Families
   IG (isotropic Gaussian)        1

 Exchange with the gas
   Drag                           Schiller-Naumann
   Heat                           Ranz-Marshall (Nu = 2 + 0.6 Re^0.5 Pr^1/3)
   Blowing                        none

 Material 1 (A)
   Evaporation                    CEM
   Interface                      VLE
   Liquid                         ITC
   Boiling                        off
   Combustion                     none
   Solidification                 off
 =========================================================================================

 =========================================================================================
 Numerical scheme
 =========================================================================================
 Space
   Reconstruction                 MUSCL
   Flux limiter                   vanleer

 Time
   Scheme                         explicit RK2
 =========================================================================================
```

Check it before a long run:

- `Time step`: global means time-accurate, local steady state; `Gas`: `not coupled` means no gas field was found;
- the number of families of each closure is the one you meant;
- `Reconstruction` says `MUSCL` if you asked for it, not `first order`;
- every boundary type you expect is listed. A type that is missing has no face carrying it.

The exchange with the gas and each material's evaporation and combustion appear only in a coupled run; the drop's
interface, liquid and boiling models only when it evaporates.

With MPI, ICE also prints how it split the blocks among the ranks:

```
  MPI partition: 4 blocks over 2 ranks, balance 100.0% of ideal
```

## Measuring performance

ICE times its own iterations. Switch the timers on in `[ICE-IO]`; `shell-diter` sets
how often they report:

```ini
[ICE-IO]
timers      = true
shell-diter = 10
```

At 80 cores (`4 × 20`) on the [benchmark](reference/parallel.md#how-ice-scales), a report looks like this:

```text
 ICE Timing | Iter 40 | 10 iters | wall/iter  3.3361E-01 s | rank min  3.3359E-01 avg  3.3361E-01
            | imbalance  0.0 % | exchange wait    5.9 % | collective wait    2.2 %
 ICE Phases | source  3.7526E-02 s ( 11.2 %) | flux  2.4066E-01 s ( 72.1 %)
            | halo  4.6516E-02 s ( 13.9 %)
 ICE Ranks  | compute/iter max  3.2143E-01 s (rank 0) | min  2.9485E-01 s (rank 2) | mean  3.0659E-01 s | spread   4.8 %
 ICE Cycles | core-cycles/iter  6.9599E+10 | aggregate    208.62 GHz
```

For numbers you can compare:

- run enough iterations to have several reports, and read the **last** one: the first
  includes the start-up;
- switch the solution output off (a large `sol-diter`) and keep `res-diter` large;
- repeat each configuration and keep the fastest run.

### Core-cycles, not only seconds

`core-cycles/iter` is the work of one iteration summed over every rank and thread.
With perfect parallelism it does not change as cores are added, so its ratio,
$C(1)/C(N)$, is the parallel efficiency without the effect of the processor's clock.
That effect is large: on the benchmark node, one busy core runs at 3.87 GHz and
eighty at 2.61 GHz, so a full node loses a third of its speed per core to the chip's
power management, not to ICE.

The counter needs a C compiler at configure time (`ICE_CYCLES`, on by default).
Without it the `ICE Cycles` line is missing and the timers report seconds only.
