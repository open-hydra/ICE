# Parallel Execution

ICE runs in parallel with MPI, OpenMP, or both: MPI shares the mesh blocks among
processes (ranks), and OpenMP shares the cells of a block among the threads of each
rank. The same cores can therefore be used in several ways. On 80 cores:

```text
 1 rank  × 80 threads
 4 ranks × 20 threads
 8 ranks × 10 threads
16 ranks ×  5 threads
```

This page explains how to choose among them, and how to launch a run. How well
ICE scales is in [Parallel Scaling & Memory](reference/parallel.md).

## How ICE divides the work

**MPI shares whole blocks.** The blocks go to the ranks largest first, each to the
rank with the least work so far, and a block is never split. Ranks beyond the number
of blocks have nothing to do, so cut the mesh into at least as many blocks as ranks —
ideally a multiple of them. ICE prints how even the split is:

```text
  MPI partition: 12 blocks over 12 ranks, balance 100.0% of ideal
```

A balance well under 100 % means the blocks are unequal: the fix is in the mesh, not
in the launch command. (ATLAS MDB cuts a mesh into balanced blocks.)

**OpenMP shares the cells of a block.** One large block threads as well as many small
ones, so there is no need to add blocks for the threads. When the threads of one rank
span several sockets and the rank holds several blocks, ICE gives each block to the
threads of one socket (*thread groups*), so a block's memory stays on its socket. This
is automatic on Linux when the threads are pinned (`OMP_PROC_BIND`): ICE reads each
thread's socket from the kernel, which other systems (macOS) do not offer, so there
the threads form one group unless asked otherwise. `ICE_THREAD_GROUPS=<n>` forces `n`
groups on any system, and `1` turns them off.

**Every rank holds the whole domain**, and updates only its own blocks. Before each
Runge-Kutta stage, the ranks exchange the cells their neighbours' ghost cells need;
rank 0 gathers the solution and writes the files. The memory per rank therefore does
not fall as ranks are added: the node's memory, not its cores, limits the number of
ranks ([Memory](reference/parallel.md#memory)).

**The answer does not depend on the configuration**: a run on any number of ranks and
threads is bit-for-bit identical to a serial one. See
[Multi-block and MPI](../vv/multiblock-mpi.md).

## Choosing a configuration

| Symbol | What it is | How to find it |
| --- | --- | --- |
| `S` | Sockets (NUMA domains) per node | `numactl --hardware` |
| `C` | Cores per socket | `lscpu` |
| `B` | Mesh blocks | ICE's `MPI partition` line, or the ATLAS MDB log |
| `M` | Memory of one rank | the memory of a one-rank run |

For `R` ranks:

1. **Cover every socket**: use at least one rank per socket, or spread the threads of
   one rank over all of them.
2. **Keep each rank's threads on one socket** when the number of ranks allows it.
3. **Check `B ≥ R`**: extra ranks do nothing.
4. **Check `R × M` against the node's memory**: this is usually the real limit.

On a node of 4 sockets × 20 cores:

| Cores | Ranks × threads | Note |
| ---: | ---: | --- |
| 20 | `4 × 5` | one rank per socket |
| 40 | `4 × 10` | one rank per socket |
| 80 | `4 × 20` | one rank per socket: the default choice |
| 80 | `1 × 80` | the least memory; pin the threads (`OMP_PROC_BIND=close`). With several blocks, thread groups make it almost as fast as `4 × 20` |
| 160 | `8 × 20` | two nodes, the same layout on each |
| 240 | `12 × 20` | three nodes, the same layout on each |

Avoid:

- one rank's threads packed on **one socket** while the others sit idle;
- more ranks than blocks;
- more ranks than the node's memory holds;
- interleaving the memory pages over the sockets (`numactl --interleave=all`): it
  makes a run slower, not faster.

## Launching

### One node

With Intel MPI, four ranks of twenty threads, one rank per socket:

```bash
export OMP_NUM_THREADS=20
export OMP_PLACES=cores
export I_MPI_PIN_DOMAIN=omp

mpirun -n 4 -ppn 4 /path/to/bin/ICE
```

With Open MPI:

```bash
mpirun --map-by socket:PE=$OMP_NUM_THREADS --bind-to core \
       -np 4 /path/to/bin/ICE
```

With OpenMP only, spread the threads over the sockets explicitly — by default they
fill one socket at a time:

```bash
export OMP_NUM_THREADS=80
export OMP_PLACES=cores
export OMP_PROC_BIND=spread
/path/to/bin/ICE
```

### Several nodes

Keep the same layout on every node:

```bash
export OMP_NUM_THREADS=20
mpirun -n 12 -ppn 4 /path/to/bin/ICE     # 3 nodes × 4 ranks × 20 threads
```

## Checking the placement

A run whose threads are not where you meant is still a valid run, only slower, and
nothing warns you. Check before trusting a timing:

```bash
I_MPI_DEBUG=4 mpirun -n 4 -ppn 4 ./bin/ICE 2>&1 | grep -i 'rank.*pin\|domain'
```

Each rank should report its own set of cores, and the sets should cover the sockets
you intended (`numactl --hardware` gives the map of sockets and cores).

## Quick reference

| Goal | How |
| --- | --- |
| Use every socket | at least one rank per socket, or `OMP_PROC_BIND=spread` |
| Keep memory local | each rank's threads on one socket; no page interleaving |
| Save memory | fewer ranks, more threads |
| Avoid idle ranks | at least as many blocks as ranks |
| Scale to more nodes | the same layout on every node |
| Measure | `timers = true`, the last report, the fastest of several runs |
| Measure efficiency | `core-cycles/iter`, not seconds |
| Check the placement | `I_MPI_DEBUG=4` and the core of each rank |
