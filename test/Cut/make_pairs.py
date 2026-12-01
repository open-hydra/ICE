#!/usr/bin/env python3
"""The stored cut-overlap pairs, written in closed form by write_cut_pair (test/verification/common.py) as ATLAS's
BCB writes them: G, the cut block, is block 1, H, the owner, block 2.

  MK-box   H inside G, every face of H a 105 face (the pairs of the cut-overlap gates at r = 1)
  MK-thin  the same in x and y, one cell in z of 1e-3 of G's cell size: a 2-D mesh, whose closure is measured against
           the side of a cell in its plane
  MK-side  the blocks overlap in y between walls of both, G's face 3 a 106 face inside H whose second ghost layer
           takes donors in H's first ghost layer, and wall records of G whose cell is retired
  MK-aligned  H inside G with its faces on node lines of G, one cell 1e-3 thick: the cells of G that touch H are cut
           cells open whole, their face on H closed (the time step's equality with the whole cells')
  MK-wedge the same on a wedge of one degree about x, r from 1
  MK-periodic  MK-box with G periodic, its outer faces 201 (the connection rows of test/fast/refusals)

Each pair is a case ICE runs, a uniform MK cloud at rest (input.ini, INPUT/part-ic.tec, part-phase.txt, part-bc.txt,
part-cut.txt), which the refusal rows of test/fast/refusals break one thing at a time in a copy of; and for the
reader's unit test (test/unit/test_cut_reader.f90)
unit/mesh.txt (per block its cell counts and its nodes along x, y, z, the digits of the mesh file) and unit/expect.txt
(what the reader must store, in its own layout; on a wedge its first line is the number of blocks and the angle in
degrees, and the nodes along y are the radii:
  COUNTS ncut nretired ngroups nfaces npieces
  C b i j k class hi hj hk mi mj mk volume vgroup x y z   every cell of CELLS: holder and other member of its group
                                                           (itself and 0 outside one, 0 and 0 when retired), its open
                                                           volume, the volume of its group (its own outside one), the
                                                           position it stands for (the group's centroid in a group)
  F b d i j k A Nx Ny Nz                                   every face of FACES: area and unit normal (closed: 0 and the
                                                           normal of the whole face)
  P b i j k f n Sx Sy Sz                                   every 105 record: its pieces, the sum of their area vectors
  Q b i j k n Sx Sy Sz                                     every cut cell: the same
  R b i j k nd, then nd lines D b i j k w                  every retired cell: its donors)
Run from this folder: python3 make_pairs.py"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'verification'))
from common import (cut_pair, cut_pair_blocks, cut_pair_nodes, write_cut_pair, write_tec_blocks,  # noqa: E402
                    write_tec_nodes, write_ini)

E = '%24.16E'


def expect(pair, cut_lines, path):
    """unit/expect.txt from the cut file as written (the values the reader reads)"""
    cells, faces, pcs, ret = {}, [], [], []
    q = 0
    while q < len(cut_lines):
        p = cut_lines[q].split()
        q += 1
        if p[0] in ('CUT', '#', 'PAIRS'):
            q += int(p[1]) if p[0] == 'PAIRS' else 0
            continue
        n = int(p[1])
        for _ in range(n):
            t = cut_lines[q].split()
            q += 1
            if p[0] == 'CELLS':
                cells[tuple(int(v) for v in t[:4])] = (int(t[4]), int(t[5]), float(t[6]), [float(v) for v in t[7:10]])
            elif p[0] == 'FACES':
                faces.append((tuple(int(v) for v in t[:5]), [float(v) for v in t[5:8]]))
            elif p[0] == 'PIECES':
                pcs.append((tuple(int(v) for v in t[:5]), tuple(int(v) for v in t[5:9]), [float(v) for v in t[9:12]]))
            else:
                don = []
                for _ in range(int(t[4])):
                    u = cut_lines[q].split()
                    q += 1
                    don.append((tuple(int(v) for v in u[:4]), float(u[4])))
                ret.append((tuple(int(v) for v in t[:4]), don))
    members = {}
    for c, (cl, g, v, x) in cells.items():
        if g:
            members.setdefault(g, []).append(c)
    out = ['COUNTS %d %d %d %d %d' % (sum(1 for v in cells.values() if v[0] == 1),
                                      sum(1 for v in cells.values() if v[0] == 2), len(members), len(faces), len(pcs))]
    for c in sorted(cells, key=lambda c: (c[0], c[3], c[2], c[1])):
        cl, g, v, x = cells[c]
        if cl == 2:
            hold, mate, vg = (0, 0, 0), (0, 0, 0), 0.0
        elif g:
            a, b = members[g]
            hold = min(a, b, key=lambda m: (m[3], m[2], m[1]))[1:]
            mate = (b if c == a else a)[1:]
            va, vb = cells[a][2], cells[b][2]
            vg = va + vb
            x = [(va * cells[a][3][e] + vb * cells[b][3][e]) / (va + vb) for e in range(3)]
        else:
            hold, mate, vg = c[1:], (0, 0, 0), v
        out.append(('C %d %d %d %d %d %d %d %d %d %d %d' + (' ' + E) * 5) %
                   (c + (cl,) + tuple(hold) + tuple(mate) + (v, vg) + tuple(x)))
    for fk, S in faces:
        A = (S[0] ** 2 + S[1] ** 2 + S[2] ** 2) ** 0.5
        N = [s / A for s in S] if A > 0.0 else [1.0 if e == fk[1] - 1 else 0.0 for e in range(3)]
        out.append(('F %d %d %d %d %d' + (' ' + E) * 4) % (fk + (A,) + tuple(N)))
    byrec, bycell = {}, {}
    for h, g, S in pcs:
        for key, store in ((h, byrec), (g, bycell)):
            n, s = store.get(key, (0, [0.0, 0.0, 0.0]))
            store[key] = (n + 1, [s[e] + S[e] for e in range(3)])
    for key in byrec:
        n, s = byrec[key]
        out.append(('P %d %d %d %d %d %d' + (' ' + E) * 3) % (key + (n,) + tuple(s)))
    for key in bycell:
        n, s = bycell[key]
        out.append(('Q %d %d %d %d %d' + (' ' + E) * 3) % (key + (n,) + tuple(s)))
    for c, don in ret:
        out.append('R %d %d %d %d %d' % (c + (len(don),)))
        for v, w in don:
            out.append(('D %d %d %d %d ' + E) % (v + (w,)))
    path.write_text('\n'.join(out) + '\n')


def mesh(pair, path):
    out = ['%d' % 2] if not pair['wedge'] > 0.0 else ['%d %.15E' % (2, pair['wedge'])]
    for xn, yn, zn in cut_pair_blocks(pair):
        out.append('%d %d %d' % (len(xn) - 1, len(yn) - 1, len(zn) - 1))
        for nodes in (xn, yn, zn):
            out.append(' '.join('%.15E' % v for v in nodes))
    path.write_text('\n'.join(out) + '\n')


def main():
    os.chdir(str(HERE))
    for name, layout, thin, wedge, periodic, comment in (
            ('MK-box', 'box', False, 0.0, False, 'ICE test/Cut/make_pairs.py: H inside G, closed form'),
            ('MK-thin', 'box', True, 0.0, False,
             'ICE test/Cut/make_pairs.py: H inside G, one cell 1e-3 thick, closed form'),
            ('MK-side', 'side', False, 0.0, False,
             'ICE test/Cut/make_pairs.py: G and H overlapping between walls, closed form'),
            ('MK-aligned', 'aligned', True, 0.0, False,
             'ICE test/Cut/make_pairs.py: H inside G on its node lines, one cell 1e-3 thick, closed form'),
            ('MK-wedge', 'aligned', False, 1.0, False,
             'ICE test/Cut/make_pairs.py: H inside G on its node lines, a wedge of one degree, closed form'),
            ('MK-periodic', 'box', False, 0.0, True,
             'ICE test/Cut/make_pairs.py: H inside G, G periodic, closed form')):
        pair = cut_pair(layout, 1, thin, wedge)
        if periodic:
            pair['codes'][1] = {f: (201 if c == 400 else c) for f, c in pair['codes'][1].items()}
        bc, cut = write_cut_pair(name, pair, comment)
        (HERE / name / 'unit').mkdir(parents=True, exist_ok=True)
        expect(pair, cut, HERE / name / 'unit' / 'expect.txt')
        mesh(pair, HERE / name / 'unit' / 'mesh.txt')
        # A cloud of 1 kg/m3 at rest: every check of the set-up runs on it
        blocks = []
        names = ['rp1', 'up1', 'vp1', 'wp1', 'Tp1', 'np1']
        for (xn, yn, zn), zone in zip(cut_pair_blocks(pair), ('G', 'H')):
            nc = (len(xn) - 1) * (len(yn) - 1) * (len(zn) - 1)
            state = [[v] * nc for v in (1.0, 0.0, 0.0, 0.0, 300.0, 1.0e9)]
            if wedge > 0.0:
                blocks.append(((len(xn), len(yn), len(zn)), cut_pair_nodes(pair, zone), state, zone))
            else:
                blocks.append((xn, yn, zn, state, zone))
        if wedge > 0.0:
            write_tec_nodes(Path(name) / 'INPUT' / 'part-ic.tec', names, blocks)
        else:
            write_tec_blocks(Path(name) / 'INPUT' / 'part-ic.tec', names, blocks)
        (Path(name) / 'INPUT' / 'part-phase.txt').write_text('condensed-dispersed phase\nA 1\n')
        write_ini(Path(name) / 'input.ini', {
            'ICE-Parameters': {'iter-threshold': 1},
            'ICE-Numerics': {'time-scheme': 'RK2', 'cfl': 0.5, 'time-accurate': True,
                             'space-reconstruction': 'first-order'},
            'ICE-Physics': {'drag': 'NoDrag', 'heat-transfer': 'NoHeat', 'density': 2000,
                            'specific-heat': 1000, 'emissivity': 0},
            'ICE-Family1': {'closure': 'MK'},
            'ICE-IO': {'ic-format': 'tecplot ascii', 'sol-format': 'tecplot ascii'}})
        print('%s: %d cut cells, %d groups, %d retired, %d faces, %d pieces, ratio %.6f' % (
            name, sum(1 for v in pair['cells'].values() if v[0] == 1), pair['ngroups'], len(pair['retired']),
            len(pair['faces']), len(pair['pieces']), pair['ratio']))


if __name__ == '__main__':
    main()
