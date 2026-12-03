# Initial-Condition Format

What the variables are, and their order, is in [Initial Conditions](../initial-conditions.md).

## File layout

A Tecplot ASCII file has one `ZONE` per block, in `BLOCK` packing, with the
coordinates at the nodes and the rest at the cell centres:

```
VARIABLES ="x" "y" "z" "rho_p1" "u_p1" "v_p1" "w_p1" "T_p1" "n_p1"
ZONE T = Block1, I=101, J=101, K=2, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-9]=CELLCENTERED)
<I*J*K x values>
<I*J*K y values>
<I*J*K z values>
<(I-1)*(J-1)*(K-1) rho_p1 values>
...
```

`I`, `J` and `K` count **nodes**: a block of $n_x \times n_y \times n_z$ cells has
`I = nx+1`, and so on. A 2-D case has `K=2`, a 1-D case `J=K=2`; ICE infers the
dimensions from the cell counts.

!!! warning "Write the `VARIABLES` line as one line, with spaces between the names"
    Fortran list-directed output wraps it at 80 columns and runs the quoted names
    together. ICE then sees one very long name, finds no blocks, and fails later with
    no hint of why. Write it with an explicit `'(A)'` format.

A restart reads the same layout from `OUTPUT/field.*`: see [Restarting](../restart.md).
