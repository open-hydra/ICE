# Finite Volumes

ICE uses a cell-centred finite-volume method on multi-block structured hexahedral
grids. For cell $i$,

$$
\frac{d \mathbf{U}_i}{d t}
= -\frac{1}{\Omega_i} \sum_{f \in \partial \Omega_i} \hat{\mathbf{F}}_f \cdot \hat{\mathbf{n}}_f \, A_f
  + \mathbf{S}_i ,
$$

with $\Omega_i$ the cell volume, $A_f$ the face area and $\hat{\mathbf{n}}_f$ the outward
unit normal.

## Cell geometry

Face areas, normals, volumes and the three cell lengths are computed once, at set-up, from
the node coordinates. The volume of a cell is the integral of the Jacobian determinant of
the trilinear map of its eight nodes,

$$
\Omega = \frac{1}{6} \sum_d \mathbf{e}_d \cdot (\mathbf{S}_d^- + \mathbf{S}_d^+),
$$

with $\mathbf{e}_d$ the mean edge of direction $d$ and $\mathbf{S}_d^\mp$ the area vectors
(half the cross product of the diagonals) of its two faces of that direction.

- It is exact on every cell, twisted faces included, so the cell volumes add up to the
  volume their boundary encloses.
- A cell whose volume is zero, or turned over, stops the set-up.

## Ghost layers and the dimension of the mesh

Each block carries **two ghost layers** on every face. Nothing about the dimensions has to
be declared:

- the mesh is 3-D if a block has more than one cell in $k$, 2-D if not and a block has more
  than one cell in $j$, and 1-D otherwise. The flux loops over a direction with one cell
  simply do no work;
- a 2-D mesh is an **axisymmetric wedge** when, in every block, the $k = 1$ node plane is the
  $k = 0$ plane turned about the $x$ axis by the same angle, and **plane** when it is the
  $k = 0$ plane translated. Every node is checked to 1 % of the thickness of its block; a
  mesh with blocks of both kinds, or a block that fits neither, stops at setup. The setup
  summary names the type.

The ghost nodes, one layer beyond every face, are extrapolated linearly along the index
lines, $\mathbf{x}_{-1} = 2\mathbf{x}_0 - \mathbf{x}_1$, so a ghost cell has the width of the
first cell across the face, whatever the stretching. Beyond the side faces of a wedge they
are rotated by its angle instead.

## The same answer on any number of threads

The interior faces of a block are swept in two passes, odd faces then even, so that two
faces sharing a cell never add into it at the same time. This makes the OpenMP result
independent of the thread count. Boundary faces are handled separately, from the ghost
values.
