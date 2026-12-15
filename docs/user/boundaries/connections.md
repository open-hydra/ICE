# Connections & Chimera

`101` joins the faces of two blocks and `201` closes a periodic direction: the ghost cells come from the neighbouring
block, and the flux through the face is computed once, for both blocks. `102` joins blocks that overlap.

## Chimera (`102`) { #chimera }

ATLAS BCB finds the cells of an overlapping block that cover each ghost layer, and
writes their volume weights, which add up to 1 per layer. ICE blends these donor cells
in conservative variables, so the interpolation conserves mass, momentum and energy.

ICE stops at setup if the weights of a layer add up to nearly zero: ATLAS found no
donor for it. Partial coverage is **not** caught, because ATLAS normalises the weights
over the donors it did find. Check `chimera.log` from the BCB run.

[Chimera Overset](../../vv/chimera.md) shows the accuracy this reaches.

## Cut-overlap (`105`, `106`) { #cut-overlap }

An owner block H lies over part of a block G and cuts it. ATLAS BCB writes the cut file `INPUT/<prefix>cut.txt` beside
the BC file: which cells of G lie inside H (retired), which ones a face of H crosses (cut: only their open part, outside
H, is solved; one with less than half of its volume open steps together with a face neighbour as a group), and the
pieces, the parts of each `105` face of H inside each cut cell. ICE reads and checks the file at setup, and stops,
naming the file, the line or the record and the cell, on anything that does not fit the mesh or the BC file.

- The flux between the two blocks is one flux per piece, between H's cell and the cut cell (its group): what leaves
  one enters the other, so mass and momentum are conserved across the cut. A `106` face carries nothing of its own; a
  face of G that H covers whole carries nothing.
- With `space-reconstruction = MUSCL`, the cells of G next to the cut (its cut cells, the cells of its groups and
  their neighbours: the band) take their state at a face or a piece from their group's or their own value and a
  least-squares gradient over the cells around them (at an edge or a corner of symmetry or wall faces, the mirror
  images of the cells across them), limited so that no value there leaves the range of those cells
  and no density goes below 0; at first order where the cell or one of those cells is empty (a density at or below
  10⁻⁶ kg/m³). H's cell takes its state at a piece from its own MUSCL slopes. A state at a face or a piece that is
  unphysical (a negative density or pressure) has its slopes halved until it is not, as at any face
  ([Boundary Faces](../../theory/numerics/boundaries.md)); no other bound applies there: a bound on H's density
  gradient at its pieces and a rule that gives an empty side no velocity were measured and not taken. Every other face
  keeps ICE's MUSCL. At a mirror face (`200`, `300`, `301`) of a band cell only the momentum (with AG the
  tensor) crosses, as at any mirror face. The set-up prints `Cut-overlap, second order:` with the band's size.
- The ghost cells of a `105` face are a weighted blend of G's donors, those of a `106` face of H's; a retired cell
  is filled from H in the same way, and takes no step of its own. The ghost cells that read a retired cell are filled
  again once it is.
- A cut cell steps on its open geometry: its open faces along the directions the mesh resolves and its pieces. A
  group has one residual over its volume, one step and one state for both of its cells.
- The solution file holds the class of each cell last (`cut_class`: 0 active, 1 cut, 2 retired); a restart reads and
  ignores it.
- A coupler reads and writes a group at its holder, per unit volume of the group (`cut_class`, `holder_of` and
  `cell_volume` of `ICE_Mod_Exchange`); a birth, absorption or removal at a retired cell or at the group's other
  cell stops ICE.

Implicit residual smoothing is off on such a mesh: `irs = true` stops ICE at setup with `[ERROR] ICE:
[ICE-Numerics] irs = true on a mesh with cut-overlap boundaries (105/106) is not supported by this version: set irs =
false`, and at the step after a reading of `input.ini` that sets it. It runs on one grid level and one MPI rank, and a
BC file may not hold both chimera (`102`) and cut-overlap records. On this version the cut region of a cut block may
not reach a connection or periodic face (`101`, `201`) of that block: such a record whose face the cut file lists, or
whose cell is retired on either side or on both, stops ICE at setup. So does a `106` record whose cell is neither cut
nor retired, and a BC file with one copy per family whose copies do not hold family 1's `105` and `106` records.
Chained pairs are not read either: a donor of a `106` record or of a retired cell that is a ghost cell of a cut or
retired cell (its block the cut block of another pair) stops ICE at setup, as ATLAS refuses that layout. Nor is a
mesh that holds a periodic sector (`200` on the k faces of a 3-D block), whatever block it is.

A shock standing on the cut is not treated: nothing at the cut sharpens or damps it, and an overshoot of 2.5 to 6 %
was measured for such a shock in tests of the method. Keep a standing shock off the overlap.

A density that an update leaves negative is floored, as on any mesh; on a cut-overlap mesh the count's line is
followed by `[WARNING] [ICE::state_update] cut-overlap mesh, so far: most negative density before the floor X kg/m3
(family p, block b, cell i j k), mass the floor added Y kg` (at the shell cadence, so that a coupled run shows it
too, and `over the run` at the end), Y the mass the floor left in the solution.

The set-up stops (`error stop 1`) with one of these lines, `<bc>` and `<cut>` the files `INPUT/<prefix>bc.txt` and
`INPUT/<prefix>cut.txt`:

- `[ERROR] ICE: [ICE-Multigrid] levels = N with cut-overlap boundaries (105/106): a cut-overlap mesh runs on one grid
  level (set levels = 1)`
- `[ERROR] ICE: cut-overlap boundaries (105/106) run on one MPI rank, and this run has N ranks`
- `[ERROR] ICE: <bc> holds cut-overlap records (105/106) but <cut> is missing`, and `[ERROR] ICE: <cut> is present but
  <bc> holds no cut-overlap record (105/106)`
- `[ERROR] ICE: <bc> holds both chimera (102) and cut-overlap (105/106) records`
- `[ERROR] ICE: block b is a periodic sector (200 on its k faces), and a periodic sector on a mesh with cut-overlap
  boundaries (105/106) is not supported by this version: run the sector without the cut, or the cut on a wedge or a
  planar mesh`
- `[ERROR] ICE: <cut> line L: format version N, and this version reads CUT 1`
- `[ERROR] ICE: <cut> line L (CELLS): the cell (block b, cell i j k) is not a cell of the mesh`, and the same of a face
  in FACES, `the face (block b, cell i j k, direction d) is not a face of the mesh`
- `[ERROR] ICE: <cut>: cut cell (block b, cell i j k) does not close: |open faces - pieces| = X h^2 > 1e-9 h^2`
- `[ERROR] ICE: <cut>: cut cell (block b, cell i j k): open volume X, not positive`, or `open volume X above the
  volume of the cell, V, by Z of it, more than 1e-9`
- `[ERROR] ICE: <cut>: group G is not two face neighbours with one small cut cell`
- `[ERROR] ICE: <bc> record R (code 105): donor (block b, cell i j k) is a retired cell, or a group member that is not
  its holder`
- `[ERROR] ICE: <bc> record R (code 106): donor (block b, cell i j k) is neither an interior cell of block b nor a
  ghost cell of its first layer across one face, the only ghost cells ICE fills`, and the same of a donor of a
  retired cell, `<cut> RETIRED cell (block b, cell i j k): donor ...`

Every other line of the cut file that does not fit the mesh or the BC file stops it as well, naming the file, the line
or the record, and the cell.

At second order, the band's least squares takes the cell across an edge or a corner of the block only between mirror
faces (`200`, `300`, `301`). Where a connection or periodic face (`101`, `201`), or a face of any other kind, meets
another face, it leaves that cell out and is one-sided there: through a connection the cell is two hops away (across
the face, then one cell along the other block), which this version does not take. The one-sided stencils cost
accuracy along such edges: on a pair whose cut spans the section between extrapolation faces (`400`), a field of the
coordinate normal to the cut departs from that symmetry, from the edge columns inward, by up to 10⁻⁵ with MK and
2·10⁻³ (IG) or 6·10⁻³ (AG) after 40 steps; between walls (`300`) it keeps it to round-off. On a connection or periodic
face of a band cell, the ghost's side of the flux takes the ghost cell's value.
