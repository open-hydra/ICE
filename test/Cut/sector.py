#!/usr/bin/env python3
"""A stored pair's case (a copy of test/Cut/<pair>, 3-D) with one more block, a periodic sector apart from the pair:
2 x 2 x 2 cells over x in [2, 2.2], r in [0.5, 0.7] and 10 degrees about x (its node plane k = 2 the plane k = 0
turned), 200 on its k faces (setup_sectors makes it a sector) and 400 on the others, every cell holding the first
cell's values of the case's initial solution. A mesh with cut-overlap boundaries and a periodic sector: the Refusals
row of that refusal.

Usage: sector.py <case dir>"""
import math
import sys
from pathlib import Path

NI, NJ, NK = 2, 2, 2
X0, X1, R0, R1, ANGLE = 2.0, 2.2, 0.5, 0.7, 10.0


def main(case):
    ic = Path(case) / 'INPUT' / 'ic.tec'
    lines = ic.read_text().split('\n')
    while lines and not lines[-1].strip():
        lines.pop()
    head = lines[0]
    nvar = head.count('"') // 2 - 3
    zone = next(n for n, line in enumerate(lines) if line.lstrip().startswith('ZONE'))
    dims = dict(t.split('=') for t in lines[zone].replace(' ', '').split(',') if t[:2] in ('I=', 'J=', 'K='))
    nnode = int(dims['I']) * int(dims['J']) * int(dims['K'])
    end = next((n for n in range(zone + 1, len(lines)) if lines[n].lstrip().startswith('ZONE')), len(lines))
    first = [float(v) for v in ' '.join(lines[zone + 1:end]).split()]
    ncell = (int(dims['I']) - 1) * (int(dims['J']) - 1) * (int(dims['K']) - 1)
    cell1 = [first[3 * nnode + v * ncell] for v in range(nvar)]
    X, Y, Z = [], [], []
    for k in range(NK + 1):
        t = math.radians(ANGLE) * (k / NK - 0.5)
        for j in range(NJ + 1):
            r = R0 + (R1 - R0) * j / NJ
            for i in range(NI + 1):
                X.append(X0 + (X1 - X0) * i / NI)
                Y.append(r * math.cos(t))
                Z.append(r * math.sin(t))
    lines.append(' ZONE  T = S, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED)'
                 % (NI + 1, NJ + 1, NK + 1, 3 + nvar))
    for v in (X, Y, Z):
        lines.append(' '.join('%.15E' % a for a in v))
    for v in cell1:
        lines.append(' '.join('%.15E' % v for _ in range(NI * NJ * NK)))
    ic.write_text('\n'.join(lines) + '\n')

    bc = Path(case) / 'INPUT' / 'bc.txt'
    b = len([n for n, line in enumerate(lines) if line.lstrip().startswith('ZONE')])
    rows = []
    for f in range(1, 7):
        d = (f - 1) // 2
        at = 1 if f % 2 == 1 else (NI, NJ, NK)[d]
        cells = {0: [(at, j, k) for k in range(1, NK + 1) for j in range(1, NJ + 1)],
                 1: [(i, at, k) for k in range(1, NK + 1) for i in range(1, NI + 1)],
                 2: [(i, j, at) for j in range(1, NJ + 1) for i in range(1, NI + 1)]}[d]
        for c in cells:
            rows.append('%8d%8d%8d%8d%8d%8d' % ((b,) + c + (f, 200 if f > 4 else 400)))
    text = bc.read_text()
    bc.write_text(text + ('' if text.endswith('\n') else '\n') + '\n'.join(rows) + '\n')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
