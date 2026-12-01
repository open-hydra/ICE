# Boundary Conditions

ICE reads its boundary conditions from `INPUT/bc.txt`, a table written by
[ATLAS BCB](https://open-hydra.github.io/ATLAS/user-guide/bcb/). The type of each face
is chosen in ATLAS; ICE applies the table.

Every block has two layers of ghost cells around it. A boundary condition sets the
ghost cells, and the flux through the boundary face is then computed from them with
the same reconstruction and Riemann solver as an interior face.

## Boundary codes

| Code | Type | What ICE does |
|------|------|---------------|
| `0` | None | The ghost copies the interior cell, and no flux crosses. For the faces of a direction the mesh does not resolve, such as faces 5 and 6 of a planar 2-D case |
| `101` | Connection | The ghost cells come from the neighbouring block; the flux through the face is computed once, for both blocks |
| `201` | Periodic | As `101` |
| `102` | Chimera | Each ghost layer is a weighted blend of donor cells of an overlapping block ([Connections & Chimera](boundaries/connections.md#chimera)) |
| `105`, `106` | Cut-overlap | A face of an owner block inside the block it cuts (`105`), and a face of the cut block inside the owner (`106`), with the cut file `INPUT/<prefix>cut.txt`: the flux crosses the cut through pieces ([Connections & Chimera](boundaries/connections.md#cut-overlap)) |
| `200` | Axisymmetry | The side faces of an axisymmetric wedge: the neighbouring wedges, the cell turned about the axis; a mirror elsewhere ([Symmetry, Walls & Axisymmetry](boundaries/symmetry-walls.md#axisymmetry-200)) |
| `300` | Symmetry | Reflects the cloud: no drop crosses it ([Symmetry, Walls & Axisymmetry](boundaries/symmetry-walls.md#symmetry-and-walls-300-301)) |
| `301` | Wall | Lets the drops moving out through it leave and reflects the others: a wall, or an outer face meant as an outflow for the drops ([Symmetry, Walls & Axisymmetry](boundaries/symmetry-walls.md#symmetry-and-walls-300-301)) |
| `400` | Extrapolation | The ghost copies the interior cell: a zero-gradient outflow ([Inlets & Extrapolation](boundaries/inlets-extrapolation.md#extrapolation-400)) |
| `401` | Inlet, as ratios to the gas | [Inlets](boundaries/inlets-extrapolation.md#inlets) |
| `402` | Inlet, absolute values | [Inlets](boundaries/inlets-extrapolation.md#inlets) |
| `403` | Inlet, the speed as a ratio to the gas | [Inlets](boundaries/inlets-extrapolation.md#inlets) |
| `411` | A `401` whose speed comes from an acceleration length | [Acceleration length](boundaries/inlets-extrapolation.md#acceleration-length) |
| `413` | A `403` whose speed comes from an acceleration length | [Acceleration length](boundaries/inlets-extrapolation.md#acceleration-length) |

Any other code stops ICE at setup.

## Guides and formats

| Codes | Page |
|---|---|
| `101`, `201`, `102`, `105`, `106` | [Connections & Chimera](boundaries/connections.md) |
| `200`, `300`, `301`, and directions with a single cell | [Symmetry, Walls & Axisymmetry](boundaries/symmetry-walls.md) |
| `400`–`403`, `411`, `413` | [Inlets & Extrapolation](boundaries/inlets-extrapolation.md) |
| The records, and the copies of several families | [Boundary-Condition Records](reference/boundary-conditions.md) |

With [grid levels](advanced/grid-levels.md), each level has its own file. With a
[phase name](case-directory.md#names-of-the-files), the files carry its prefix.
