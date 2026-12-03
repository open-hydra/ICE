# Parallel Scaling & Memory

How well ICE scales, and the memory it takes. To choose a configuration and launch it, see
[Parallel Execution](../parallel.md); to measure your own runs, [Log & Timing](../log.md#measuring-performance).

## How ICE scales

The benchmark is a cube of 192³ = 7,077,888 cells: one family with the IG closure,
one-way coupled to a frozen Taylor–Green vortex, RK2 with MUSCL and the van Leer
limiter, CFL 0.5. The machine has 4 sockets × 20 cores per node, with no
hyperthreading. Each rank count runs its own cut of the mesh.

| Cores | Nodes | Ranks × threads | Time per iteration | Speed-up | Core-cycle efficiency |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | `1 × 1` | 13.13 s | 1.0 | 100.0 % |
| 4 | 1 | `4 × 1` | 3.335 s | 3.9 | 98.4 % |
| 8 | 1 | `4 × 2` | 1.726 s | 7.6 | 95.9 % |
| 16 | 1 | `4 × 4` | 0.905 s | 14.5 | 96.2 % |
| 20 | 1 | `4 × 5` | 0.742 s | 17.7 | 95.9 % |
| 40 | 1 | `4 × 10` | 0.428 s | 30.7 | 89.4 % |
| 80 | 1 | `4 × 20` | 0.295 s | 44.5 | 82.1 % |
| 160 | 2 | `8 × 20` | 0.148 s | 89.0 | 82.4 % |
| 240 | 3 | `12 × 20` | 0.101 s | 130.5 | 80.6 % |

The core-cycle efficiency stays near 96 % up to a quarter of a node, is 82 % on a full
node, and holds at 81 % on three nodes. The speed-up is lower than the core count
mostly because of the clock: in seconds, a full node reaches 56 % of linear.

Part of the remaining loss is not parallel overhead: cutting the mesh adds ghost cells,
4.2 % more cells at 4 ranks and 10.4 % at 12, which the one-rank run does not compute.

<figure>
  --8<-- "docs/user/images/scaling-envelope.svg"
<figcaption>The same curve, as measured in September 2026, before the optimisations of October: they made every multi-rank point 10 to 14 % faster.</figcaption>
</figure>

### MPI, OpenMP or both

All three work, and their differences are small compared with the effect of thread
placement. Core-cycle efficiency, measured in September 2026:

| Cores | OpenMP `1 × N` | MPI `N × 1` | Hybrid `4 × N/4` |
| ---: | ---: | ---: | ---: |
| 4 | 99.0 % | 97.5 % | 97.5 % |
| 8 | 96.8 % | 94.7 % | 95.7 % |
| 16 | 95.2 % | 91.3 % | 95.1 % |
| 20 | 94.6 % | — | 95.5 % |
| 24 | — | 86.8 % | — |
| 40 | 90.6 % | — | 89.2 % |
| 80 | 83.4 % | — | 80.8 % |

- **OpenMP alone reads highest because it computes no ghost cells**: it runs the uncut
  mesh. Credited for its ghost cells, the hybrid `4 × 20` is the more efficient.
- **Pure MPI stops early because of memory, not efficiency**: 24 ranks already hold
  143 GB on one node.

<figure>
  --8<-- "docs/user/images/scaling-modes.svg"
<figcaption>The three modes, September 2026.</figcaption>
</figure>

### The rank/thread split

At 80 cores on one node, every split is within 3 % of the fastest, while its memory
varies fifteenfold (September 2026):

| Layout | Ranks per socket | Time per iteration | Memory of the node |
| --- | ---: | ---: | ---: |
| `1 × 80` | — | 0.324 s | 6.2 GB |
| `8 × 10` | 2 | 0.327 s | 45.2 GB |
| `16 × 5` | 4 | 0.333 s | 92.8 GB |
| `4 × 20` | 1 | 0.334 s | 24.5 GB |

**Do not over-tune this.** Choose the number of ranks from the memory and the blocks,
and move on. After the October optimisations `4 × 20` takes 0.293 s and `1 × 80` (one
block) 0.303 s: one rank per socket stays the default.

<figure>
  --8<-- "docs/user/images/scaling-layout.svg"
<figcaption>The rank/thread split at 80 cores, September 2026.</figcaption>
</figure>

### Across nodes

Adding nodes is nearly free. Compared with one full node:

| | Speed-up | Of linear |
| --- | ---: | ---: |
| 160 cores, 2 nodes | 2.00 × | 100 % |
| 240 cores, 3 nodes | 2.93 × | 98 % |

The computation itself scales almost perfectly across nodes; what grows is the
exchange of ghost cells. If wall-clock time matters most, spreading a case over more
nodes costs little efficiency — only node-hours.

<figure>
  --8<-- "docs/user/images/scaling-nodes.svg"
<figcaption>Scaling across nodes, September 2026.</figcaption>
</figure>

## Memory

Every rank holds the whole domain, so the memory of a node grows with the number of
ranks instead of shrinking. On the benchmark (7 M cells):

| Ranks on the node | 1 | 2 | 4 | 8 | 16 | 24 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Memory (GB) | 6.2 | 12.4 | 24.3 | 45.1 | 93.0 | 143.0 |

That is about 6 GB per rank at this size: a node of 187 GB holds about 30 ranks, so pure
MPI on 80 cores (some 480 GB) is out of reach. When memory is tight, use fewer ranks
and more threads per rank.

Each grid level of `[ICE-Multigrid]` adds a full set of arrays on every rank, about an
eighth of the fine grid's in 3-D and a quarter in 2-D, for the whole run.

<figure>
  --8<-- "docs/user/images/scaling-memory.svg"
<figcaption>Memory against the number of ranks, September 2026.</figcaption>
</figure>

## Known limits

- **Memory per rank**: the whole domain on every rank caps the number of ranks per
  node.
- **Blocks**: ranks beyond the number of blocks are idle, and unequal blocks show in the
  `balance` figure. Cut the mesh for the number of ranks you intend to use.
- **Equal cells are not equal work**: even at 100 % cell balance, the ranks' compute
  times differ by up to 6 %. The cost per cell depends on the solution, and a symmetry
  face costs more than a connection.
- **Many small blocks on one rank over several sockets** are slow without thread
  groups, which need pinned threads and at least as many blocks as sockets.
- **Output is serial**: rank 0 writes alone. Keep `sol-diter` large in big parallel
  runs.
- **One problem size**: these measurements are one 7 M-cell case. Larger meshes, more
  families or more physics will behave differently.
