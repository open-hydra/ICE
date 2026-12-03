# Details & Limits of a Restart

A restart of the same kind as the run that wrote the solution — steady after steady,
or time accurate after time accurate — goes on exactly as the uninterrupted run would:
the same iteration count, the same output times and numbers, the same residual
reference. ICE stores these counters in every solution it writes.

Otherwise the restart starts its counters afresh, as a new run does:

- a time-accurate restart from a steady solution starts at $t = 0$;
- a restart from a solution without the counters (written by another program or an
  older ICE) measures `res-threshold` from its own first residual, and says so.

ICE stops instead of guessing in two cases: a Tecplot solution with no
`SOLUTIONTIME` in its zone header (use it as an initial condition, with
`newrun = true`), and a counter that is not finite or out of range. A VTK solution
with no `TIME` is read as time 0.

With grid levels, the restart resumes on the level of the solution. `field` is
written on the finest level only, so a restart from it skips the coarse levels.

??? note "Rows written after the solution"
    A run may go on after its last solution, and write residual and probe rows the
    restart will write again. The restart removes them first:

    - from a solution with the counters, any format: the residual rows and the probe
      iteration rows after its iteration count and, time accurate, the probe time rows
      after its time;
    - from a `tecplot ascii` solution without the counters: in a steady restart the rows
      of later iterations; in a time-accurate one the residual rows and the probe time
      rows of later times (the probe iteration rows stay, since such a restart counts
      its iterations from 0).

    In a file written by several runs whose count started again, only the rows after
    the last row not later than the solution go. A last row cut in the middle goes too,
    and a missing final newline is added. From the other solutions nothing is removed:
    delete those rows by hand, and end the file with a newline.
