# Boundary-Condition Records

What each code does is in [Boundary Conditions](../boundary-conditions.md); the data lines of the inlets are in
[Inlets](../boundaries/inlets-extrapolation.md#inlets).

## File format

There is one record per boundary **cell**. A record starts with the line

```
block  i  j  k  face  code
```

followed by the data lines its code needs. The faces are numbered 1 and 2 for the low
and high $i$ sides, 3 and 4 for $j$, 5 and 6 for $k$. The cell is the interior cell
against the face, so a face-2 record has $i = n_x$, a face-4 record $j = n_y$.

A block has $2\,(n_y n_z + n_x n_z + n_x n_y)$ boundary cells, and the table holds one
record for each. A header line whose sixth column is not `0` or a three-digit code
stops the run, naming the record: that is what a file in an older format looks like.

### Several families

A phase can have several materials, each with several populations
(`<material> <populations>` in the ATLAS phase file). ATLAS then writes the whole table
once per (material, population) pair: the copies differ only in the data of their inlet
records. ICE matches them with its families:

| Copies in the file | What ICE does |
|---|---|
| 1 | Every family uses it. This is the single-population case. |
| One per family | Copy *c* belongs to family *c*. ICE identifies the copies by their order, so the file must keep ATLAS's: blocks in mesh order, the copies of a block together, each copy over the same cells. |
| Any other number | The setup stops: binding a wrong copy would inject the wrong particles without any other sign. |

For example, a phase with two materials, the first in two populations, needs three
`[ICE-FamilyN]` sections; family 3 is the second material.

## Ghost cells

??? note "The second ghost layer"
    `101` and `201` copy it from the neighbour, `102` blends its own donors. On `200`,
    `300`, `301` and inlet faces it follows the first layer's rule: the mirror image of
    the second interior cell, a copy of it, or the injected state again. `400` builds it
    by second-order extrapolation, $P_{g2} = 3P_{g1} - 3P_m + P_{m+1}$, which gives the
    second interior cell again. `0` leaves it unset, since no stencil reaches it.
