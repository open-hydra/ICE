# Cut-overlap

Two cases on a mesh whose owner block H lies over part of a block G and cuts it
([Connections & Chimera](../../user/boundaries/connections.md#cut-overlap)). Both build the pair as
ATLAS's BCB writes it, the BC file with its `105` and `106` records and the cut file, from the
blocks' extents (`common.cut_pair`). R runs the first order on a pair whose owner sits inside G;
S runs the second order on a pair whose cut spans G's whole section.

| Case | ctest | What it pins down | Reference |
|---|---|---|---|
| [R](#r-a-cloud-on-a-cut-overlap-pair) | `CutOverlap` | The first order across a cut: a free stream kept, mass and momentum conserved across the pieces, no density floored, a steady inflow, drag, two families | Closed form |
| [S](#s-a-field-of-one-coordinate) | `CutSymmetry` | The second order next to the cut: a field of the coordinate normal to the cut kept so, between walls, extrapolation faces and inlets | Symmetry |

## R. A cloud on a cut-overlap pair

**Setup.** G = $[-0.25, 1] \times [0, 1]^2$ of cells $1/(12r)$; H =
$[0.27, 0.27 + 8/15] \times [0.29, 0.69] \times [0.31, 0.71]$ of cells 0.8 of G's, inside G,
every face of H a `105` face, G's faces extrapolation (`400`). The wedge pair is the same in
$(x, r - 1)$, one cell of one degree in $k$. The masses and momenta are composite: H's cells
and G's cells but the retired ones, each with its volume in ICE (the open one of a cut cell;
the two cells of a group hold one state and count once, with the group's volume).

| Leg | What is run | What is measured |
|---|---|---|
| R1 | A uniform cloud, $r = 1$ and the wedge pair, MK, IG and AG, 20 steps | $\rho$, $\mathbf u$ and the pressures kept, to $6\times10^{-10}\,t_\text{end}$ |
| R2 | A cloud $\rho = (1 - r^2/R^2)^2$, $r = 2$, G's outer faces periodic (`201`, the pair closed), forward Euler to $t = 0.5$ | The composite mass and momentum within $9\times10^{-14}$ of their start at every solution; the two cells of each group alike, bit for bit; H's mass changed by at least 0.25 of the cloud's (it crossed the pieces) |
| R3 | The cloud of R2, and two clouds moving into each other, on the pair and on G alone | No density floored |
| R4 | An inlet (`402`, 1 kg/m³ at 1 m/s) on G's face 1, local steps, `res-threshold` $10^{-10}$ | The run stops on the residual; the uniform inflow in every cell but the retired ones to $10^{-9}$ |
| R5 | Case A's cloud at rest in its gas (one-way coupled, Stokes drag) | $u_g(1 - e^{-t/\tau})$ to $10^{-5}$ of $u_g$ in every cell but the retired ones, all of them alike to $10^{-12}$; the same run in two thread groups bit for bit |
| R6 | Two MK families on one copy of the BC file | Each family's free stream (R1) and conservation (R2); each in company bit for bit itself alone |

## S. A field of one coordinate

**Setup.** G = $[0, 1] \times [0.14, 1] \times [0, 1]$ of $12 \times 10 \times 12$ cells and H =
$[0, 1] \times [0, 0.47] \times [0, 1]$ of $12 \times 7 \times 12$, on the same node lines along
$x$ and $z$: H's face $y = 0.47$ (`105`) cuts G across its whole section, and G's face
$y = 0.14$ (`106`) lies inside H. The field depends on $y$ only:
$\rho = 1 + 0.4 \sin(2\pi y)\cos(3y)$, $v = 0.4 \sin(\pi y)$, $u = w = 0$ (IG: $P$, AG: $P_{11}$,
$P_{22}$, $P_{33}$ proportional to $\rho$). MUSCL with minmod and with van Leer, RK2 at CFL 0.4,
40 steps, MK, IG and AG.

**What is measured.** In every cell of both blocks but the retired ones, $|u|$ and $|w|$, and
across every row $j$ of each block the spread (largest less smallest over $i$ and $k$) of
$\rho$, $v$ and the closure's pressures, each to $10^{-13}$. The band's least squares and its
faces are symmetric about the planes of the side faces only if every ghost cell it reads stands
where its state belongs: a ghost that copies or mirrors its cell at the image of the cell's
position (the cut cell's open part, whose centroid lies off its whole cell's), an injected state
on the face.

| Leg | Side faces | Largest $\lvert u \rvert$, $\lvert w \rvert$ | Largest spread |
|---|---|---|---|
| S1 | Every face across $x$ and $z$ a wall (`300`); the band meets two walls in its corner columns | $1.8\times10^{-16}$ | $1.1\times10^{-15}$ |
| S2 | The 2-D pair (one cell in $z$), faces across $x$ extrapolation (`400`) | $2.0\times10^{-16}$ | $1.1\times10^{-15}$ |
| S3 | S2 with faces across $x$ inlets (`402`) of zero mass flux: they mirror the cell | $2.0\times10^{-16}$ | $1.1\times10^{-15}$ |
| S4 | S2 with $u = 0.5$ m/s: face 1 extrapolation, face 2 an inlet of zero mass flux the drops leave by (it copies the cell); $\lvert u - 0.5 \rvert$ | $5.0\times10^{-16}$ | $1.3\times10^{-15}$ |

G's inlet records at its rows 1 to 3 (S3, S4) are on retired cells, inside H; the units of row 4
read their ghosts as points across a face of the block.

The 2-D legs S2 to S4 keep the symmetry because no edge of two side faces is left: in 3-D the
band is one-sided across an edge of two faces that are not mirror faces, which breaks it at the
corner columns ([Connections & Chimera](../../user/boundaries/connections.md#cut-overlap)).

**What fails it.** A ghost that copies or mirrors its cell standing elsewhere than at the cell's
image: a `400` ghost at its own whole-cell centroid (S2: MK row spreads up to $1.5\times10^{-3}$,
IG and AG $\lvert u \rvert$ up to $6.5\times10^{-3}$); an inlet ghost on the face's centre (S3: MK
spreads up to $2.8\times10^{-3}$, IG and AG $\lvert u \rvert$ up to $1.3\times10^{-3}$; S4: spreads up
to $2.8\times10^{-3}$); and the cell's average on the ghost's side of a `400` face instead of the
band's state there (S2: IG and AG $\lvert u \rvert$ up to $5.4\times10^{-6}$).

**Not covered.** An inlet with a mass flux keeps its ghost on the face's centre, where the state it
injects stands. While the drops leave through it, that ghost copies the cell there: S4 with a mass
flux at face 2 spreads its rows by $1.5\times10^{-3}$ to $2.8\times10^{-3}$. A leg that injects
cannot be posed this way: the inlet column's stencil is one-sided, and a curved $\rho(y)$ alone
spreads its rows by $1.4\times10^{-3}$, in cells the cut does not touch.
