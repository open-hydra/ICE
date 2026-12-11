#!/usr/bin/env python3
"""S: a field of one coordinate kept so by the second order of a cut-overlap mesh, walls, extrapolation faces or inlets
at its sides.

The pair common.cut_pair('flat', 1): G = [0, 1] x [0.14, 1] x [0, 1] (12 x 10 x 12 cells) and the owner H = [0, 1] x
[0, 0.47] x [0, 1] (12 x 7 x 12), the same node lines along x and z: H's face y = 0.47 (105) cuts G across its whole
section, G's face y = 0.14 (106) lies inside H, every face across x and z is a wall (300) of both blocks, so the band
of G meets the walls along its sides and, in its four corner columns, two walls at once. The field depends on y only:
rho = 1 + 0.4 sin(2 pi y) cos(3 y), v = 0.4 sin(pi y), u = w = 0 (IG: P, AG: P11, P22, P33 proportional to rho, as
common.write_cut_case writes them).

  S1 MK, IG and AG, MUSCL with minmod and with van Leer, RK2 cfl 0.4, 40 steps: in every cell of both blocks but the
     retired ones |u| and |w| at most 1e-13, and across every row j of each block the spread (largest less smallest
     over i and k) of rho, v and the closure's pressures at most 1e-13: what the mirror symmetry of the band's
     least-squares stencils (the images of the cells across the walls, at edges and corners too) and of its wall
     faces (the same face state on both sides whether a normal velocity of round-off size mirrors the ghost or copies
     it) leaves at round-off. Measured 1.8e-16 and 1.1e-15 at most.
  S2 S1 on the 2-D pair common.cut_pair('flat', 1, thin=True) whose faces across x are extrapolation faces (400) of
     both blocks: the band meets them along its sides, where its cut cells' and groups' states at a face lie off their
     cell's average. Kept to round-off only if a 400 ghost of the band stands at its cell's image across the face (it
     copies the cell, a cut cell's open part too) and both sides of such a face take the band's state there, as a
     copied ghost gives ICE's MUSCL. Measured 2.0e-16 and 1.1e-15 at most; RED with the ghost at its own whole-cell
     centroid (MK row spreads 1.3e-3 and 1.5e-3, IG and AG |u| up to 6.5e-3) and with the cell's average on the
     ghost's side of the face (IG and AG |u| up to 5.4e-6, spreads up to 1.6e-5; MK passes). 2-D because in 3-D the
     band is one-sided across an edge of two 400 faces (only mirror faces give the cell across an edge), which breaks
     the symmetry at the corner columns.
  S3 S2 with the faces across x inlets (402) of zero mass flux, of both blocks: their ghosts mirror the cell, as a
     wall's would (u = 0). G's records at rows 1 to 3 are on retired cells (inside H): the units of row 4 read those
     ghosts as points across a face of the block. Kept to round-off only if an inlet ghost that mirrors or copies its
     cell stands at its cell's image, as a 400 or a wall ghost does. Measured 2.0e-16 and 1.1e-15 at most; RED with
     the ghost on the face's centre (MK row spreads 2.2e-3 and 2.8e-3, IG and AG |u| up to 1.3e-3, spreads up to
     4.3e-3).
  S4 S2 with a stream u = U4 = 0.5 m/s across: face 1 of both blocks 400, face 2 an inlet (402) of zero mass flux that
     the drops leave by (its ghost copies the cell); |u - U4| in place of |u|. Measured 5.0e-16 and 1.3e-15 at most
     (as with face 2 a 400 face); RED with the ghost on the face's centre (MK row spreads 1.5e-3 and 1.8e-3, IG and AG
     |u - U4| up to 1.45e-3, spreads up to 2.8e-3). An inlet with a mass flux keeps its ghost on the face's centre,
     where the state it injects stands, also while the drops leave through it and its ghost copies the cell: S4 with a
     mass flux at face 2 spreads its rows by 1.5e-3 to 2.8e-3; not a leg.

ICE_BIN selects the binary; ICE_KEEP_WORK keeps work/ after a pass."""
import math
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import (Report, cut_pair, cut_pair_cells, write_cut_case, run_ice, read_solution, try_run,  # noqa: E402
                    inlet_payload)

WORK = HERE / 'work'
BOUND = 1e-13
PRESSURES = {'MK': [], 'IG': [4], 'AG': [4, 7, 9]}
U4 = 0.5                       # the stream of S4 along x [m/s]


def state(x):
    y = x[1]
    return 1.0 + 0.4 * math.sin(2.0 * math.pi * y) * math.cos(3.0 * y), 0.0, 0.4 * math.sin(math.pi * y), 0.0


def stream(x):
    rho, _, v, w = state(x)
    return rho, U4, v, w


def run(d):
    run_ice(d)
    return True


def s1(rep):
    symmetry(rep, 'S1', cut_pair('flat', 1))


def s2(rep):
    pair = cut_pair('flat', 1, thin=True)
    for b in (1, 2):
        pair['codes'][b][1] = pair['codes'][b][2] = 400
    symmetry(rep, 'S2', pair)


def inlets(pair, faces):
    """pair with faces of both blocks made inlets (402) of zero mass flux"""
    pair['payload'] = {}
    for b in (1, 2):
        for f in faces:
            pair['codes'][b][f] = 402
            pair['payload'][(b, f)] = inlet_payload(0.0, 1.0, 300.0, 5e-5)
    return pair


def s3(rep):
    symmetry(rep, 'S3', inlets(cut_pair('flat', 1, thin=True), (1, 2)))


def s4(rep):
    pair = inlets(cut_pair('flat', 1, thin=True), (2,))
    for b in (1, 2):
        pair['codes'][b][1] = 400
    symmetry(rep, 'S4', pair, stream, U4)


def symmetry(rep, tag, pair, st=state, u0=0.0):
    for lim in ('minmod', 'vanleer'):
        for closure in ('MK', 'IG', 'AG'):
            d = WORK / ('%s-%s-%s' % (tag.lower(), lim, closure))
            write_cut_case(d, pair, st, 40, 1e9, scheme='RK2', cfl=0.4, closure=closure,
                           comment='ICE test/verification/S-cut-symmetry/run.py',
                           ini={'ICE-Numerics': {'space-reconstruction': 'MUSCL', 'flux-limiter': lim}})
            if try_run(rep, run, d) is None:
                continue
            uw, uw_at, spread, spread_at = 0.0, None, 0.0, None
            for z, b in enumerate(('G', 'H')):
                var = read_solution(d / 'OUTPUT' / 'field.tec', zone=z)['var']
                rows = {}
                for q, (c, _, _) in enumerate(cut_pair_cells(pair, b)):
                    if b == 'G' and c in pair['cells'] and pair['cells'][c][0] == 2:
                        continue
                    t = max(abs(var[1][q] - u0), abs(var[3][q]))
                    if t > uw:
                        uw, uw_at = t, (b,) + c
                    rows.setdefault(c[1], []).append(q)
                for iv in [0, 2] + PRESSURES[closure]:
                    for j, qs in rows.items():
                        vals = [var[iv][q] for q in qs]
                        if max(vals) - min(vals) > spread:
                            spread, spread_at = max(vals) - min(vals), (b, j, iv)
            rep.check(uw <= BOUND and spread <= BOUND, '%s %s, %s, 40 steps: |u|, |w| at most %.2e (at %s), the '
                      'spread across a row of rho, v and the pressures at most %.2e (block, row, variable %s) (bound '
                      '%.0e)' % (tag, closure, lim, uw, uw_at, spread, spread_at, BOUND))


def main():
    rep = Report('S-cut-symmetry')
    WORK.mkdir(parents=True, exist_ok=True)
    s1(rep)
    s2(rep)
    s3(rep)
    s4(rep)
    rep.close(WORK)


if __name__ == '__main__':
    main()
