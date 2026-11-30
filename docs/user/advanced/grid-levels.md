# Grid Levels

!!! example "Switch it on"
    ```ini
    [ICE-Multigrid]
    levels      = 2
    level1-iter = 5000
    level2-iter = 500
    ```

`levels = 2` adds a coarse grid with half the cells in every direction, so every block dimension must be divisible by
$2^{levels-1}$. The run starts on the coarsest level and goes to the next after its `level<n>-iter` iterations.
Theory: [Grid sequencing](../../theory/time-integration.md#grid-sequencing).

Each level needs **its own boundary file**, because the records are per boundary cell:

| Level | File |
|---|---|
| 1 (the fine grid) | `INPUT/bc.txt` |
| 2 | `INPUT/bc2.txt` |
| *n* | `INPUT/bc<n>.txt` |

ATLAS BCB writes them all when `MG-levels` is set in its `[ATLAS-Parameters]`, so the two settings must agree. ICE
checks the number of records of each file against its level and stops if they differ.
