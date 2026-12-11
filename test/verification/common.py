"""Shared machinery for ICE's code-verification cases.

These cases compare ICE against a solution known independently of ICE (a closed form, or an accurate integration of

the ODE the solver is supposed to integrate), not against a stored output. They build their own input files in a scratch directory, so there is no case data to keep in the repository and no reference to regenerate.

The physical setup is always spatially uniform (or uniformly advected), so the

answer per cell is the same everywhere and the mesh only has to be big enough to

exercise the flux loops.

"""

import math

import os

import re

import shutil

import subprocess

import sys

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

ICE_BIN = Path(os.environ.get('ICE_BIN', str(ROOT / 'bin' / 'ICE')))

GREEN, RED, RESET = '\033[92m', '\033[91m', '\033[0m'

TOLL = 1.e-20          # the guard ICE adds to its denominators (Lib_Drag, Mod_Sources)*



# ---------------------------------------------------------------------------

#  Case construction*

# ---------------------------------------------------------------------------

def linspace(a, b, n):

    """n equally spaced values from a to b inclusive."""

    if n == 1:

        return [a]

    return [a + (b - a) * i / (n - 1) for i in range(n)]



def _fmt(values):

    return '\n'.join(' %.15E' % v for v in values)



def _nodal(xn, yn, zn, component):

    """Expand a node coordinate over the (K, J, I) ordering Tecplot BLOCK uses."""

    out = []

    for z in zn:

        for y in yn:

            for x in xn:

                out.append((x, y, z)[component])

    return out



def write_tec(path, names, xn, yn, zn, cellvars, zone='B1'):

    """Structured single-zone Tecplot BLOCK file: nodal x,y,z then cell-centred data."""

    write_tec_blocks(path, names, [(xn, yn, zn, cellvars, zone)])



def write_tec_blocks(path, names, blocks):

    """write_tec with one zone per mesh block, blocks = [(xn, yn, zn, cellvars, zone)]."""

    nvar = 3 + len(names)

    lines = [' VARIABLES ="x" "y" "z" ' + ' '.join('"%s"' % v for v in names)]

    for xn, yn, zn, cellvars, zone in blocks:

        lines.append(' ZONE  T = %s, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, '

                     'VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED)' % (zone, len(xn), len(yn), len(zn), nvar))

        lines += [_fmt(_nodal(xn, yn, zn, c)) for c in (0, 1, 2)]

        lines += [_fmt(v) for v in cellvars]

    Path(path).write_text('\n'.join(lines) + '\n')



def inlet_payload(massflux, speed, T, radius):
    """Payload of an inlet record: mass flux, speed, temperature, radius (code 402); code 401 reads the
    same columns as krho, kV, kT, radius, the first three ratios to the local gas."""
    return '%.10e %.10e normal normal %.10e %.10e 0.0 Dirac 0.0' % (
        massflux, speed, T, radius)


def mixture_401(payloads, families=1, g=0.0):
    """The 401 payloads as ATLAS writes them under the mixture rule over the dispersed phases of a cell: field 1
    krho/(1 - krho_tot) and a 10th field G, the sum of gp over the 402/403 records of the cell (``g``; 0 without
    them). krho_tot is the sum of the krho of every family of the cell: the payloads' first fields in the readers'
    order, or, with one payload, its value counted once per family (a one-copy table speaks for every family). Field
    1 is computed from the printed krho, the value ICE reads, so that ICE's injection at G = 0 is the one of the former
    krho/(1 - sum krho) to the last bit."""
    ks = [float(p.split()[0]) for p in payloads]
    tot = 0.0
    for k in ks:
        for _ in range(families if len(ks) == 1 else 1):
            tot += k
    return ['%.16e %s %.16e' % (k / (1.0 - tot), ' '.join(p.split()[1:]), g) for k, p in zip(ks, payloads)]


def bc_rows(nx, ny, nz, mode='extrapolation', block=1, inlet=None, code=402):
    """Return ATLAS-format BC rows for one mesh block.

    ``inlet`` is an already formatted inlet payload for face 1, written under ``code``.
    """
    rows = []

    def header(i, j, k, f, code):
        return '%8d%8d%8d%8d%8d%8d' % (block, i, j, k, f, code)

    def connection(i, j, k, f):
        # The ghost cells of face f take the cells behind the opposite face.
        src, fs = (nx, 2) if f == 1 else (1, 1)
        return ['%8d%8d%8d%8d%8d%8d%8d%8d%8d' %
                (block, src, j, k, fs, 1, 0, 0, 1)]

    side = 201 if mode == 'periodic-x' else 400

    for f, i0 in ((1, 1), (2, nx)):
        for k in range(1, nz + 1):
            for j in range(1, ny + 1):
                if f == 1 and inlet is not None:
                    rows.append(header(i0, j, k, f, code))
                    rows.append('   ' + inlet)
                    continue

                rows.append(header(i0, j, k, f, side))
                if side == 201:
                    rows.extend(connection(i0, j, k, f))

    for f, j0 in ((3, 1), (4, ny)):
        for k in range(1, nz + 1):
            for i in range(1, nx + 1):
                rows.append(header(i, j0, k, f, 400))

    for f, k0 in ((5, 1), (6, nz)):
        for j in range(1, ny + 1):
            for i in range(1, nx + 1):
                rows.append(header(i, j, k0, f, 0))

    return rows


def write_bc(path, nx, ny, nz, mode='extrapolation', inlets=None, code=402, families=1, mixture=True, g=0.0):
    """Write an ATLAS-format BC file for a single block.

    With ``inlets`` set, one complete BC table is written per family in
    ATLAS material/population order. Each inlet is a formatted payload
    (inlet_payload) or a dict with the keys gp, v, T and r, written under ``code``. Code 401 payloads
    are written as ATLAS writes them (mixture_401, ``families`` for a single payload, ``g`` the G of the
    cell), or as given with ``mixture`` False (a file of an ATLAS before the mixture rule, without G).
    """
    def payload(spec):
        if isinstance(spec, str):
            return spec
        return inlet_payload(spec['gp'], spec['v'], spec['T'], spec['r'])

    if inlets is None:
        rows = bc_rows(nx, ny, nz, mode)
    else:
        payloads = [payload(spec) for spec in inlets]
        if code == 401 and mixture:
            payloads = mixture_401(payloads, families, g)
        rows = [
            row
            for pl in payloads
            for row in bc_rows(nx, ny, nz, mode, inlet=pl, code=code)
        ]

    Path(path).write_text('\n'.join(rows) + '\n')


# ---------------------------------------------------------------------------
#  Cut-overlap pairs: the files ATLAS's BCB writes for two overlapping blocks (bc.txt with the records 105 and 106,
#  cut.txt), computed in closed form for axis-aligned blocks
# ---------------------------------------------------------------------------

CUT_SMALL = 0.5 - 1e-12    # a cut cell of a smaller open fraction joins a face neighbour (the writer's rule)


class CutAxis(object):
    """One index direction of a block: the uniform nodes lo + (hi - lo) i / n, i = 0..n, as write_tec_blocks prints
    them (the values ICE reads), and the centres of its cells, those of the ghost cells (index < 1 or > n) on the same
    lattice."""

    def __init__(self, lo, hi, n):
        self.nodes = [float('%.15E' % (lo + (hi - lo) * i / n)) for i in range(n + 1)]
        self.lo, self.hi, self.n = self.nodes[0], self.nodes[-1], n
        self.h = (self.hi - self.lo) / n

    def cell(self, i):
        return self.nodes[i - 1], self.nodes[i]

    def centre(self, i):
        if 1 <= i <= self.n:
            return 0.5 * (self.nodes[i - 1] + self.nodes[i])
        return self.lo + (i - 0.5) * self.h


def _overlap(a0, a1, b0, b1):
    return max(0.0, min(a1, b1) - max(a0, b0))


def _face_cells(f, n):
    """The cells (i, j, k) of face f of a block of n cells, in the order bc.txt lists them"""
    d = (f - 1) // 2
    at = 1 if f % 2 == 1 else n[d]
    if d == 0:
        return [(at, j, k) for k in range(1, n[2] + 1) for j in range(1, n[1] + 1)]
    if d == 1:
        return [(i, at, k) for k in range(1, n[2] + 1) for i in range(1, n[0] + 1)]
    return [(i, j, at) for j in range(1, n[1] + 1) for i in range(1, n[0] + 1)]


def _ghost(cell, f, layer, n):
    """Ghost cell `layer` (1, 2) of the boundary cell `cell` across its face f"""
    d = (f - 1) // 2
    g = list(cell)
    g[d] = 1 - layer if f % 2 == 1 else n[d] + layer
    return g


def _key(c):
    """(k, j, i): the order in which the writer takes cells, and its rule for the holder of a group"""
    return (c[2], c[1], c[0])


def _donors(axes, P, rule, cls=None, hold=None):
    """The writer's donor weights of the point P in the lattice of the cell centres of a block (axes): trilinear over
    the 8 centres around P (4 on a block one cell thick), zero weights left out; rule 'owner' (106 ghost cells, retired
    cells) keeps the interior cells and the ghost cells of the first layer across one face; rule 'cut' (105 ghost
    cells) keeps the interior cells that are not retired, a member of a group standing for its holder; the kept
    weights summed per donor and divided by their sum. [((i, j, k), w)] in (k, j, i) order, as the writer lists them."""
    n = [ax.n for ax in axes]
    two_d = n[2] == 1
    base, s = [], []
    for a in range(3):
        if two_d and a == 2:
            base.append(1)
            s.append(0.0)
            continue
        ax = axes[a]
        i0 = min(max(int(math.floor((P[a] - ax.centre(0)) / ax.h)), 0), n[a])
        t = (P[a] - ax.centre(i0)) / ax.h
        if abs(t) <= 1e-12:
            t = 0.0
        if abs(t - 1.0) <= 1e-12:
            t = 1.0
        if not 0.0 <= t <= 1.0:
            raise ValueError('point %s beyond the first ghost layer of the donor block' % (P,))
        base.append(i0)
        s.append(t)
    out, wsum = [], 0.0
    for m in range(8):
        a, b, c = m % 2, (m // 2) % 2, m // 4
        if two_d and c == 1:
            continue
        w = (s[0] if a else 1.0 - s[0]) * (s[1] if b else 1.0 - s[1]) * (1.0 if two_d else (s[2] if c else 1.0 - s[2]))
        if w == 0.0:
            continue
        v = (base[0] + a, base[1] + b, base[2] + c)
        out_of = sum(1 for e in range(3) if v[e] < 1 or v[e] > n[e])
        if rule == 'owner':
            if out_of > 1 or (out_of == 1 and not any(v[e] in (0, n[e] + 1) for e in range(3))):
                continue
        else:
            if out_of > 0 or cls.get(v, 0) == 2:
                continue
            v = hold.get(v, v)
        for q, (u, _) in enumerate(out):
            if u == v:
                out[q] = (u, out[q][1] + w)
                break
        else:
            out.append((v, w))
        wsum += w
    if not out:
        raise ValueError('no donor for the point %s' % (P,))
    return sorted([(v, w / wsum) for v, w in out], key=lambda d: (d[0][2], d[0][1], d[0][0]))


class _CutGeo(object):
    """The measures of the cells of a pair: boxes, or, on a wedge of angle t about x, the planar-faced cells whose nodes
    are (x, r cos(-+t/2), r sin(-+t/2)), x and r read off the first two index directions (ICE's metrics take those
    cells). An extent e is [(x0, x1), (r0, r1), (k0, k1)]; on a wedge the k extent is the whole angle."""

    def __init__(self, wedge):
        self.wedge = wedge > 0.0
        if self.wedge:
            t = math.radians(wedge)
            self.s2, self.c2 = math.sin(0.5 * t), math.cos(0.5 * t)

    def vol(self, e):
        if not self.wedge:
            return (e[0][1] - e[0][0]) * (e[1][1] - e[1][0]) * (e[2][1] - e[2][0])
        return (e[0][1] - e[0][0]) * (e[1][1] ** 2 - e[1][0] ** 2) * self.s2 * self.c2

    def cen(self, e):
        if not self.wedge:
            return [0.5 * (e[a][0] + e[a][1]) for a in range(3)]
        r0, r1 = e[1]
        return [0.5 * (e[0][0] + e[0][1]), 2.0 / 3.0 * self.c2 * (r1 ** 3 - r0 ** 3) / (r1 ** 2 - r0 ** 2), 0.0]

    def face(self, d, q, e):
        """(area, unit normal along +d, centroid) of the part of the face of direction d at q over e's extents in the
        other two directions"""
        if not self.wedge:
            tg = [a for a in range(3) if a != d]
            A = (e[tg[0]][1] - e[tg[0]][0]) * (e[tg[1]][1] - e[tg[1]][0])
            n = [0.0, 0.0, 0.0]
            n[d] = 1.0
            x = [0.5 * (e[a][0] + e[a][1]) for a in range(3)]
            x[d] = q
            return A, n, x
        if d == 0:
            r0, r1 = e[1]
            return ((r1 ** 2 - r0 ** 2) * self.s2 * self.c2, [1.0, 0.0, 0.0],
                    [q, 2.0 / 3.0 * self.c2 * (r1 ** 3 - r0 ** 3) / (r1 ** 2 - r0 ** 2), 0.0])
        x0, x1 = e[0]
        if d == 1:
            return (x1 - x0) * 2.0 * q * self.s2, [0.0, 1.0, 0.0], [0.5 * (x0 + x1), q * self.c2, 0.0]
        r0, r1 = e[1]
        rm = 0.5 * (r0 + r1)
        sg = -1.0 if q == 0.0 else 1.0                      # the k = 0 plane at -t/2, the k = 1 plane at +t/2
        return ((x1 - x0) * (r1 - r0), [0.0, -sg * self.s2, self.c2],
                [0.5 * (x0 + x1), rm * self.c2, sg * rm * self.s2])


def cut_pair(layout='box', r=1, thin=False, wedge=0.0):
    """A cut-overlap pair of axis-aligned blocks, G (block 1, the cut block) and H (block 2, the owner, finer), and
    everything ATLAS's BCB writes for it, by the writer's rules: the classes (retired: inside H; cut: crossed by a 105
    face of H, or touching one from outside), open volumes and centroids, the listed faces (a face of a cut cell that H
    covers in part or whole), the pieces (a 105 facelet of H in a cut cell, or on its face, its area vector out of H),
    the groups (a cut cell of open fraction below CUT_SMALL with the face neighbour farthest along the sum of its
    pieces), the donors of the 105 and 106 ghost cells and of the retired cells.

    layout 'box': G = [-0.25, 1] x [0, 1]^2 of cells 1/(12 r), H = [0.27, 0.27 + 8/15] x [0.29, 0.69] x [0.31, 0.71]
      of cells 0.8 of G's, inside G, every face of H a 105 face, G's faces extrapolation (400);
    layout 'side': G = [0, 1] x [0.14, 1] x [0, 1], H = [0, 1] x [0, 0.47] x [0, 1] (cells 12 r x 10 r x 12 r and
      15 r x 7 r x 15 r): the blocks overlap in y between walls (300) of both, G's face 3 a 106 face inside H (the
      second 106 ghost layer within half a cell of H's face 3: donors in H's first ghost layer), H's face 4 a 105 face;
    layout 'flat': 'side' with H's x and z node lines those of G (12 r cells each): the cut plane y = 0.47 spans the
      whole cross-section, every face across x and z a wall (300) of both blocks;
    layout 'aligned': G = [0, 1]^3 of cells 1/(12 r), H = [1/4, 3/4] x [1/3, 2/3] x [1/3, 2/3] of 8 r x 6 r x 6 r
      cells, every face of H on a node plane of G and a 105 face, G's faces 400: the cells of G that touch a face of H
      from outside are cut cells open whole, their face on H closed and H's facelets on it their pieces.
    thin: one cell in z for both, 1e-3 of G's cell size thick, the z faces 0 (a 2-D mesh).
    wedge: an angle in degrees: one cell in k for both, a wedge about x whose side faces are 200, the blocks' x and y
      extents read as x and r - 1 (r from 1, off the axis); volumes, areas and centroids those of its planar-faced
      cells."""
    if layout == 'box':
        G = [(-0.25, 1.0, 15 * r), (0.0, 1.0, 12 * r), (0.0, 1.0, 12 * r)]
        H = [(0.27, 0.27 + 8.0 / 15.0, 8 * r), (0.29, 0.69, 6 * r), (0.31, 0.71, 6 * r)]
        codes = {1: dict.fromkeys(range(1, 7), 400), 2: dict.fromkeys(range(1, 7), 105)}
    elif layout in ('side', 'flat'):
        G = [(0.0, 1.0, 12 * r), (0.14, 1.0, 10 * r), (0.0, 1.0, 12 * r)]
        nh = 12 * r if layout == 'flat' else 15 * r
        H = [(0.0, 1.0, nh), (0.0, 0.47, 7 * r), (0.0, 1.0, nh)]
        codes = {1: {1: 300, 2: 300, 3: 106, 4: 400, 5: 300, 6: 300},
                 2: {1: 300, 2: 300, 3: 300, 4: 105, 5: 300, 6: 300}}
    elif layout == 'aligned':
        G = [(0.0, 1.0, 12 * r), (0.0, 1.0, 12 * r), (0.0, 1.0, 12 * r)]
        H = [(3 * r, 9 * r, 8 * r), (4 * r, 8 * r, 6 * r), (4 * r, 8 * r, 6 * r)]    # node indices of G, set below
        codes = {1: dict.fromkeys(range(1, 7), 400), 2: dict.fromkeys(range(1, 7), 105)}
    else:
        raise ValueError('layout is box, side, flat or aligned')
    if thin:
        t = 1e-3 * (G[0][1] - G[0][0]) / G[0][2]
        G[2] = H[2] = (0.0, t, 1)
        for b in (1, 2):
            codes[b][5] = codes[b][6] = 0
    if wedge > 0.0:
        G[1] = (G[1][0] + 1.0, G[1][1] + 1.0, G[1][2])
        if layout != 'aligned':
            H[1] = (H[1][0] + 1.0, H[1][1] + 1.0, H[1][2])
        G[2] = H[2] = (0.0, 1.0, 1)
        for b in (1, 2):
            codes[b][5] = codes[b][6] = 200
    geo = _CutGeo(wedge)
    G = [CutAxis(*a) for a in G]
    if layout == 'aligned':
        for a in range(3):
            if G[a].n > 1:
                H[a] = (G[a].nodes[H[a][0]], G[a].nodes[H[a][1]], H[a][2])
    H = [CutAxis(*a) for a in H]
    if layout == 'aligned' and not all(H[a].lo in G[a].nodes and H[a].hi in G[a].nodes for a in range(3)):
        raise ValueError('a face of H off the node planes of G')
    nG = [a.n for a in G]
    nH = [a.n for a in H]
    Hlo = [a.lo for a in H]
    Hhi = [a.hi for a in H]
    cellsG = [(i, j, k) for k in range(1, nG[2] + 1) for j in range(1, nG[1] + 1) for i in range(1, nG[0] + 1)]

    def centre(axes, c):
        return [axes[a].centre(c[a]) for a in range(3)]

    def extent(axes, c):
        return [axes[a].cell(c[a]) for a in range(3)]

    def touching(ext):
        """the faces f of H, 105 faces, that a cell of G outside H touches over an area"""
        out = []
        for d in range(3):
            tg = [a for a in range(3) if a != d]
            if not all(_overlap(ext[a][0], ext[a][1], Hlo[a], Hhi[a]) > 0.0 for a in tg):
                continue
            if ext[d][1] == Hlo[d] and codes[2][2 * d + 1] == 105:
                out.append(2 * d + 1)
            if ext[d][0] == Hhi[d] and codes[2][2 * d + 2] == 105:
                out.append(2 * d + 2)
        return out

    # ---- volumes, the part of each cell of G inside H
    V, Vo, xo, cls = {}, {}, {}, {}
    for c in cellsG:
        ext = extent(G, c)
        V[c] = geo.vol(ext)
        ov = [_overlap(ext[a][0], ext[a][1], Hlo[a], Hhi[a]) for a in range(3)]
        if geo.wedge:
            oe = [(max(ext[a][0], Hlo[a]), min(ext[a][1], Hhi[a])) for a in range(3)]
            vin = geo.vol(oe) if all(o > 0.0 for o in ov) else 0.0
        else:
            vin = ov[0] * ov[1] * ov[2]
        if vin == 0.0:
            if touching(ext):
                cls[c] = 1
                Vo[c] = V[c]
                xo[c] = geo.cen(ext)
            continue
        if vin == V[c] and all(ext[a][0] >= Hlo[a] and ext[a][1] <= Hhi[a] for a in range(3)):
            cls[c] = 2
            continue
        cls[c] = 1
        Vo[c] = V[c] - vin
        if geo.wedge:
            ce, ci = geo.cen(ext), geo.cen(oe)
            xo[c] = [(V[c] * ce[a] - vin * ci[a]) / Vo[c] for a in range(3)]
        else:
            xin = [0.5 * (max(ext[a][0], Hlo[a]) + min(ext[a][1], Hhi[a])) for a in range(3)]
            xo[c] = [(V[c] * 0.5 * (ext[a][0] + ext[a][1]) - vin * xin[a]) / Vo[c] for a in range(3)]

    # ---- pieces: the 105 facelets of H in the cut cells of G, or on the face of one that touches H
    pieces, psum = [], {}
    for f in range(1, 7):
        if codes[2][f] != 105:
            continue
        d = (f - 1) // 2
        tg = [a for a in range(3) if a != d]
        p = H[d].lo if f % 2 == 1 else H[d].hi
        sg = -1.0 if f % 2 == 1 else 1.0
        for hc in _face_cells(f, nH):
            hx = {a: H[a].cell(hc[a]) for a in tg}
            found = False
            for c in cellsG:
                ext = extent(G, c)
                if not (ext[d][0] < p < ext[d][1] or (f % 2 == 1 and ext[d][1] == p) or
                        (f % 2 == 0 and ext[d][0] == p)):
                    continue
                ov = [_overlap(ext[a][0], ext[a][1], hx[a][0], hx[a][1]) for a in tg]
                if ov[0] * ov[1] == 0.0:
                    continue
                if geo.wedge:
                    pe = [None, None, None]
                    for a in tg:
                        pe[a] = (max(ext[a][0], hx[a][0]), min(ext[a][1], hx[a][1]))
                    A, n, xp = geo.face(d, p, pe)
                    S = [sg * A * n[a] for a in range(3)]
                else:
                    S = [0.0, 0.0, 0.0]
                    S[d] = sg * ov[0] * ov[1]
                    xp = [0.0, 0.0, 0.0]
                    xp[d] = p
                    for a in tg:
                        xp[a] = 0.5 * (max(ext[a][0], hx[a][0]) + min(ext[a][1], hx[a][1]))
                if cls.get(c) != 1:
                    raise ValueError('a piece in the cell %s of G, which is not cut' % (c,))
                pieces.append(((2,) + hc + (f,), (1,) + c, S, xp))
                psum[c] = [psum.get(c, [0.0] * 3)[a] + S[a] for a in range(3)]
                found = True
            if not found:
                raise ValueError('the 105 facelet %s %d of H lies in no cut cell' % (hc, f))
    for c in cls:
        if cls[c] == 1 and c not in psum:
            raise ValueError('the cut cell %s of G holds no piece' % (c,))

    # ---- groups: a small cut cell with the free face neighbour (active, or cut and not small) farthest along the
    #      sum of its pieces; the first of the six (-i, +i, -j, +j, -k, +k) within 1e-9 of the best
    taken, groups = set(), []
    for c in cellsG:
        if cls.get(c) != 1 or not Vo[c] / V[c] < CUT_SMALL:
            continue
        cand = []
        for e in range(6):
            nb = list(c)
            nb[e // 2] += -1 if e % 2 == 0 else 1
            nb = tuple(nb)
            if not all(1 <= nb[a] <= nG[a] for a in range(3)) or nb in taken:
                continue
            if not (cls.get(nb, 0) == 0 or (cls[nb] == 1 and Vo[nb] / V[nb] >= CUT_SMALL)):
                continue
            x = geo.cen(extent(G, nb)) if geo.wedge else centre(G, nb)
            cand.append((nb, sum((x[a] - xo[c][a]) * psum[c][a] for a in range(3))))
        if not cand:
            raise ValueError('the small cut cell %s of G has no free neighbour' % (c,))
        best = max(sc for _, sc in cand)
        nb = next(nb for nb, sc in cand if sc >= best - 1e-9 * abs(best))
        taken.update((c, nb))
        groups.append((c, nb))
    groups.sort(key=lambda g: _key(min(g, key=_key)))
    gid, hold = {}, {}
    for g, (a, b) in enumerate(groups, 1):
        h = min((a, b), key=_key)
        for m in (a, b):
            gid[m] = g
            hold[m] = h

    # ---- faces of the cut cells that H covers, in part (open) or whole (closed)
    faces = {}
    for c in cellsG:
        if cls.get(c) != 1:
            continue
        for d in range(3):
            tg = [a for a in range(3) if a != d]
            for side in (0, 1):
                idx = list(c)
                idx[d] = c[d] - 1 + side
                key = (d + 1,) + tuple(idx)
                if key in faces:
                    continue
                q = G[d].nodes[idx[d]]
                if not Hlo[d] <= q <= Hhi[d]:
                    continue
                ext = {a: G[a].cell(c[a]) for a in tg}
                ov = [_overlap(ext[a][0], ext[a][1], Hlo[a], Hhi[a]) for a in tg]
                cov = ov[0] * ov[1]
                if cov == 0.0:
                    continue
                if geo.wedge:
                    fe = [None, None, None]
                    ce = [None, None, None]
                    for a in tg:
                        fe[a] = ext[a]
                        ce[a] = (max(ext[a][0], Hlo[a]), min(ext[a][1], Hhi[a]))
                    A, n, cf = geo.face(d, q, fe)
                    cov, _, cc = geo.face(d, q, ce)
                    Ao = A - cov
                    xf = [(A * cf[a] - cov * cc[a]) / Ao if Ao > 0.0 else cf[a] for a in range(3)]
                    S = [Ao * n[a] for a in range(3)]
                    faces[key] = (S, xf)
                    continue
                A = (ext[tg[0]][1] - ext[tg[0]][0]) * (ext[tg[1]][1] - ext[tg[1]][0])
                Ao = A - cov
                xf = [0.0, 0.0, 0.0]
                xf[d] = q
                for a in tg:
                    cf = 0.5 * (ext[a][0] + ext[a][1])
                    cc = 0.5 * (max(ext[a][0], Hlo[a]) + min(ext[a][1], Hhi[a]))
                    xf[a] = (A * cf - cov * cc) / Ao if Ao > 0.0 else cf
                S = [0.0, 0.0, 0.0]
                S[d] = Ao
                faces[key] = (S, xf)

    # ---- donors: retired cells and 106 ghost cells from H, 105 ghost cells from G
    retired = [(c, _donors(H, centre(G, c), 'owner')) for c in cellsG if cls.get(c) == 2]
    rec = {}
    for b, axes, n, other, rule in ((1, G, nG, H, 'owner'), (2, H, nH, G, 'cut')):
        for f in range(1, 7):
            if codes[b][f] not in (105, 106):
                continue
            for bc in _face_cells(f, n):
                layers = []
                for layer in (1, 2):
                    P = centre(axes, _ghost(bc, f, layer, n))
                    if rule == 'cut':
                        inG = tuple(min(max(int(math.floor((P[a] - G[a].lo) / G[a].h)) + 1, 1), nG[a])
                                    for a in range(3))
                        if cls.get(inG) == 2:
                            raise ValueError('a 105 ghost cell of H over a retired cell of G')
                        layers.append(_donors(other, P, rule, cls, hold))
                    else:
                        layers.append(_donors(other, P, rule))
                rec[(b,) + bc + (f,)] = layers

    # ---- the mean size ratio h_H / h_G (cube roots of the volumes; on a 2-D mesh the side in the plane)
    if thin or geo.wedge:
        ratio = math.sqrt((H[0].h * H[1].h) / (G[0].h * G[1].h))
    else:
        ratio = ((H[0].h * H[1].h * H[2].h) / (G[0].h * G[1].h * G[2].h)) ** (1.0 / 3.0)

    cells = {}
    for c in cellsG:
        x = geo.cen(extent(G, c)) if geo.wedge else centre(G, c)
        if cls.get(c) == 1:
            cells[c] = (1, gid.get(c, 0), Vo[c], xo[c])
        elif cls.get(c) == 2:
            cells[c] = (2, 0, 0.0, x)
        elif c in gid:
            cells[c] = (0, gid[c], V[c], x)
    return dict(G=G, H=H, codes=codes, cells=cells, faces=faces, pieces=pieces, retired=retired, rec=rec,
                ratio=ratio, ngroups=len(groups), hold=hold, wedge=wedge, V=V)


def cut_pair_blocks(pair):
    """The node lists (x, y, z) of G and H, for write_tec_blocks (on a wedge: x, r and the k parameter)"""
    return [tuple(ax.nodes for ax in pair[b]) for b in ('G', 'H')]


def cut_pair_nodes(pair, b):
    """The nodes of block b ('G' or 'H') of a pair, (X, Y, Z) flat in Tecplot's order (i fastest), as ICE reads them:
    on a wedge (x, r cos t, r sin t), t = -+wedge/2 on the k = 0, 1 planes"""
    xn, yn, zn = (ax.nodes for ax in pair[b])
    X, Y, Z = [], [], []
    for k, z in enumerate(zn):
        for y in yn:
            for x in xn:
                X.append(x)
                if pair.get('wedge', 0.0) > 0.0:
                    t = math.radians(pair['wedge']) * (k - 0.5)
                    Y.append(y * math.cos(t))
                    Z.append(y * math.sin(t))
                else:
                    Y.append(y)
                    Z.append(z)
    return X, Y, Z


def cut_pair_cells(pair, b):
    """The cells of block b of a pair, in Tecplot's order: [(i, j, k), the cell's centroid, its whole volume]"""
    geo = _CutGeo(pair.get('wedge', 0.0))
    axes = pair[b]
    out = []
    for k in range(1, axes[2].n + 1):
        for j in range(1, axes[1].n + 1):
            for i in range(1, axes[0].n + 1):
                e = [axes[0].cell(i), axes[1].cell(j), axes[2].cell(k)]
                out.append(((i, j, k), geo.cen(e), geo.vol(e)))
    return out


def write_tec_nodes(path, names, blocks):
    """write_tec_blocks with the nodes given whole: blocks = [((ni, nj, nk) nodes, (X, Y, Z), cellvars, zone)]"""
    nvar = 3 + len(names)
    lines = [' VARIABLES ="x" "y" "z" ' + ' '.join('"%s"' % v for v in names)]
    for (ni, nj, nk), XYZ, cellvars, zone in blocks:
        lines.append(' ZONE  T = %s, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, '
                     'VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED)' % (zone, ni, nj, nk, nvar))
        lines += [_fmt(v) for v in XYZ]
        lines += [_fmt(v) for v in cellvars]
    Path(path).write_text('\n'.join(lines) + '\n')


def write_cut_pair(case_dir, pair, comment='a cut-overlap pair in closed form'):
    """INPUT/bc.txt and INPUT/cut.txt of a pair (cut_pair) in case_dir, in ATLAS's formats; returns the
    lines of each, as written. An inlet record (401 to 403) takes the payload pair['payload'][(block, face)], a line
    (inlet_payload) or a function of the cell (i, j, k) that returns one"""
    E = '%24.16E'
    bc = []
    for b, key in ((1, 'G'), (2, 'H')):
        n = [ax.n for ax in pair[key]]
        for f in range(1, 7):
            code = pair['codes'][b][f]
            for c in _face_cells(f, n):
                bc.append('%8d%8d%8d%8d%8d%8d' % ((b,) + c + (f, code)))
                if code in (401, 402, 403):
                    pl = pair['payload'][(b, f)]
                    bc.append('   ' + (pl(c) if callable(pl) else pl))
                if code == 201:
                    # periodic: the cell behind the opposite face of the same block, the face's indices kept
                    d = (f - 1) // 2
                    src = list(c)
                    src[d] = n[d] if f % 2 == 1 else 1
                    bc.append('%8d' * 9 % ((b,) + tuple(src) + (f + 1 if f % 2 == 1 else f - 1, 1, 0, 0, 1)))
                if code in (105, 106):
                    layers = pair['rec'][(b,) + c + (f,)]
                    bc.append('%8d%8d' % (len(layers[0]), len(layers[1])))
                    for layer in layers:
                        for v, w in layer:
                            bc.append(('%8d%8d%8d%8d' + E) % ((3 - b,) + tuple(v) + (w,)))
    cut = ['CUT%8d' % 1, '# ' + comment, 'PAIRS%8d' % 1, ('%8d%8d' + E + '%8d') % (2, 1, pair['ratio'], 0)]
    cells = sorted(pair['cells'], key=_key)
    cut.append('CELLS%8d' % len(cells))
    for c in cells:
        cl, g, v, x = pair['cells'][c]
        cut.append(('%8d' * 6 + E * 4) % ((1,) + c + (cl, g, v) + tuple(x)))
    faces = sorted(pair['faces'], key=lambda f: (f[0], f[3], f[2], f[1]))
    cut.append('FACES%8d' % len(faces))
    for fk in faces:
        S, xf = pair['faces'][fk]
        cut.append(('%8d' * 5 + E * 6) % ((1,) + fk + tuple(S) + tuple(xf)))
    cut.append('PIECES%8d' % len(pair['pieces']))
    for h, g, S, xp in pair['pieces']:
        cut.append(('%8d' * 9 + E * 6) % (h + g + tuple(S) + tuple(xp)))
    cut.append('RETIRED%8d' % len(pair['retired']))
    for c, don in pair['retired']:
        cut.append(('%8d' * 5) % ((1,) + c + (len(don),)))
        for v, w in don:
            cut.append(('%8d%8d%8d%8d' + E) % ((2,) + tuple(v) + (w,)))
    d = Path(case_dir) / 'INPUT'
    d.mkdir(parents=True, exist_ok=True)
    (d / 'bc.txt').write_text('\n'.join(bc) + '\n')
    (d / 'cut.txt').write_text('\n'.join(cut) + '\n')
    return bc, cut



# The pressures of a cloud of the IG and AG closures on a cut-overlap pair, per unit density: IG's P, AG's P11, P22
# and P33 (its off-diagonal 0)
CUT_P_IG = 0.25
CUT_P_AG = (1.0, 0.25, 0.25)


def write_cut_case(d, pair, state, iters, t_end, scheme='RK2', cfl=0.5, sol_diter=10 ** 9, one_block=False,
                   sol_format='tecplot ascii', comment='a cut-overlap case', closure='MK', ini=None, families=None):
    """A case of a cloud on pair (G and H, or G alone with one_block, its 105/106 faces 400) in the directory d,
    made anew: state(x) -> (rho, u, v, w) at a cell's position (its centroid), at 300 K and 1e9 drops per kg/m3 of it,
    first order, the step the CFL condition's (dt-max 1 s). closure MK, or IG (P = CUT_P_IG rho) or AG (P11, P22,
    P33 = CUT_P_AG times rho). ini: {section: {key: value}} over the case's keys. families: [state, ...], a case of
    that many MK families of one material (state and closure unused), family p's variables numbered p, the BC file's
    one copy for all of them. Returns {block: the closure's variables per cell, rho, u, v, w first, family after
    family} as written (the values ICE reads)."""
    states = families or [state]
    if families:
        closure = 'MK'
        names = [v + str(p) for p in range(1, len(states) + 1) for v in ('rp', 'up', 'vp', 'wp', 'Tp', 'np')]
    elif closure == 'MK':
        names = ['rp1', 'up1', 'vp1', 'wp1', 'Tp1', 'np1']
    elif closure == 'IG':
        names = ['rho', 'u', 'v', 'w', 'P', 'T', 'n']
    else:
        names = ['rho', 'u', 'v', 'w', 'P11', 'P12', 'P13', 'P22', 'P23', 'P33', 'T', 'n']
    d = Path(d)
    if d.exists():
        shutil.rmtree(str(d))
    (d / 'INPUT').mkdir(parents=True)
    (d / 'OUTPUT').mkdir()
    blocks, ic = [], {}
    for b in (('G',) if one_block else ('G', 'H')):
        rows = [[] for _ in names]
        for _, x, _ in cut_pair_cells(pair, b):
            vals = ()
            for st in states:
                rho, u, v, w = st(x)
                if closure == 'MK':
                    vals += (rho, u, v, w, 300.0, 1.0e9 * rho)
                elif closure == 'IG':
                    vals += (rho, u, v, w, CUT_P_IG * rho, 300.0, 1.0e9 * rho)
                else:
                    p11, p22, p33 = (a * rho for a in CUT_P_AG)
                    vals += (rho, u, v, w, p11, 0.0, 0.0, p22, 0.0, p33, 300.0, 1.0e9 * rho)
            for q, val in enumerate(vals):
                rows[q].append(float('%.15E' % val))
        ax = pair[b]
        blocks.append(((ax[0].n + 1, ax[1].n + 1, ax[2].n + 1), cut_pair_nodes(pair, b), rows, b))
        ic[b] = rows
    write_tec_nodes(d / 'INPUT' / 'ic.tec', names, blocks)
    (d / 'INPUT' / 'phase.txt').write_text('condensed-dispersed phase\nA %d\n' % len(states))
    if one_block:
        n = [a.n for a in pair['G']]
        code = {f: pair['codes'][1][f] if pair['codes'][1][f] in (0, 200, 300) else 400 for f in range(1, 7)}
        rows = ['%8d%8d%8d%8d%8d%8d' % ((1,) + c + (f, code[f])) for f in range(1, 7) for c in _face_cells(f, n)]
        (d / 'INPUT' / 'bc.txt').write_text('\n'.join(rows) + '\n')
    else:
        write_cut_pair(d, pair, comment)
    sections = {
        'ICE-Parameters': {'iter-threshold': iters, 'time-threshold': t_end, 'res-threshold': 0.0},
        'ICE-Numerics': {'time-scheme': scheme, 'cfl': cfl, 'time-accurate': True, 'dt-max': 1.0,
                         'space-reconstruction': 'first-order'},
        'ICE-Physics': {'drag': 'NoDrag', 'heat-transfer': 'NoHeat'},
        'ICE-Phase': {'density': 2000, 'specific-heat': 1000, 'emissivity': 0},
        **{'ICE-Family%d' % p: {'closure': closure} for p in range(1, len(states) + 1)},
        'ICE-IO': {'ic-format': 'tecplot ascii', 'sol-format': sol_format, 'sol-overwrite': 'false',
                   'sol-diter': sol_diter, 'shell-diter': 10 ** 9, 'res-diter': 10 ** 9}}
    for section, keys in (ini or {}).items():
        sections.setdefault(section, {}).update(keys)
    write_ini(d / 'input.ini', sections)
    return ic


def write_ini(path, sections):

    """input.ini from {section: {key: value}}."""

    out = []

    for section, keys in sections.items():

        out.append('[%s]' % section)

        for key, value in keys.items():

            if isinstance(value, bool):

                value = 'true' if value else 'false'

            out.append('%-22s = %s' % (key, value))

        out.append('')

    Path(path).write_text('\n'.join(out))



def write_properties(path, Tmin, Tmax, cp, rho, datum='Enthalpy', h0=0.0, psat=None, zone='A',

                     lv=None, mv=None, cpv=None):

    """Condensed-material property table: one Tecplot POINT zone on T = Tmin..Tmax K.

    cp, rho, psat, lv, mv and cpv are constants or functions of T. The enthalpy integrates cp exactly

    from h(Tmin) = cp(Tmin)*Tmin + h0: cp*T + h0 for a constant cp, the cumulative

    trapezoid of the piecewise-linear cp otherwise, so the reader's h/cp check holds.

    datum names the column: 'Enthalpy' (relative, keep h0 = 0) or 'Enthalpy_abs'.

    The four header lines are the ones both of ICE's readers expect (the old one skips

    three lines and takes I= from the fourth). T is a whole kelvin, every other value

    %.10e. Returns the columns as written, parsed back from the text, so an oracle

    reads the numbers ICE reads: {'T', 'cp', 'rho', 'h', 'psat', 'lv', 'mv', 'cpv' (None when absent), 'datum'}.

    """

    return write_properties_zones(path, Tmin, Tmax, [dict(cp=cp, rho=rho, h0=h0, psat=psat, zone=zone,

                                                          lv=lv, mv=mv, cpv=cpv)], datum)[0]



def write_properties_zones(path, Tmin, Tmax, zones, datum='Enthalpy'):

    """write_properties with one zone per material, in the order of the phase file.

    zones = [dict(cp=..., rho=..., h0=0.0, psat=None, lv=None, mv=None, cpv=None, zone='A')], all on the

    rows Tmin..Tmax, all with or all without psat, and all with or all without the vapour columns

    Lv, Mv, Cpv (written after Psat, an absent one as zeros). Returns one dict per zone, as write_properties does.

    """

    def column(v):

        return [float(v(T)) for T in Ts] if callable(v) else [float(v)] * len(Ts)

    Ts = list(range(int(Tmin), int(Tmax) + 1))

    with_psat = zones[0].get('psat') is not None

    vap = ('lv', 'mv', 'cpv')

    with_vap = any(zones[0].get(k) is not None for k in vap)

    names = (['Temperature', 'Cp', 'Density', datum] + (['Psat'] if with_psat else [])

             + (['Lv', 'Mv', 'Cpv'] if with_vap else []))

    lines = ['TITLE = "Mass Thermodynamic Properties"',

             'VARIABLES = ' + ', '.join('"%s"' % v for v in names)]

    out = []

    for z in zones:

        cp, rho, h0, psat = z['cp'], z['rho'], z.get('h0', 0.0), z.get('psat')

        cps, rhos = column(cp), column(rho)

        if callable(cp):

            hs = [cps[0] * Ts[0] + h0]

            for i in range(1, len(Ts)):

                hs.append(hs[-1] + 0.5 * (cps[i - 1] + cps[i]) * (Ts[i] - Ts[i - 1]))

        else:

            hs = [cps[0] * T + h0 for T in Ts]

        cols = ([cps, rhos, hs] + ([column(psat)] if with_psat else [])

                + ([column(z[k] if z.get(k) is not None else 0.0) for k in vap] if with_vap else []))

        rows = [('%.1f' % T) + ''.join(' %.10e' % c[i] for c in cols) for i, T in enumerate(Ts)]

        lines += ['ZONE T="%s"' % z.get('zone', 'A'), 'I=%d, F=POINT' % len(Ts)] + rows

        back = list(zip(*[[float(x) for x in r.split()] for r in rows]))

        out.append({'T': list(back[0]), 'cp': list(back[1]), 'rho': list(back[2]), 'h': list(back[3]),

                    'psat': list(back[4]) if with_psat else None, 'datum': datum})

        nv = 4 + (1 if with_psat else 0)

        for i, k in enumerate(vap):

            out[-1][k] = list(back[nv + i]) if with_vap else None

    Path(path).write_text('\n'.join(lines) + '\n')

    return out



def table_lookup(table, key, T):

    """A written table column at T: linear between the rows, the end row past either end.

    The oracle's reading of a table, i.e. the rule the verification cases hold ICE to.

    """

    Ts, col = table['T'], table[key]

    if T <= Ts[0]:

        return col[0]

    if T >= Ts[-1]:

        return col[-1]

    i = min(int(math.floor(T - Ts[0])), len(Ts) - 2)

    return col[i] + (T - Ts[i]) / (Ts[i + 1] - Ts[i]) * (col[i + 1] - col[i])



# The constants of the materials, by the section of input.ini that holds them; every other key is a model
CONSTANTS = {
    'ICE-Phase': ('density', 'specific-heat', 'emissivity', 'latent-heat', 'k-liq', 'mu-liq'),
    'ICE-Evaporation': ('vapour-molar-mass', 'vapour-specific-heat', 'boiling-temperature', 'Tboil',
                        'boiling-pressure', 'lewis-number', 'alpha-e'),
    'ICE-Combustion': ('q-comb', 'T-burn', 'K-burn', 'n-burn', 'beta-part', 'T-ign', 'd-stop',
                       'd-burnout', 'd-gen'),
    'ICE-Solidification': ('T-melt', 'h-fus', 'cp-solid', 'T-nuc'),
}


def material_sections(physics):
    """{section: {key: value}} of models and constants given together: each constant in its own section, the
    models in [ICE-Physics]."""
    section = {key: name for name, keys in CONSTANTS.items() for key in keys}
    out = {'ICE-Physics': {}}
    for key, value in physics.items():
        out.setdefault(section.get(key, 'ICE-Physics'), {})[key] = value
    return out


class Case(object):

    """A generated ICE case in a scratch directory."""

    def __init__(self, work, nx=8, ny=1, Lx=1.0, Ly=None, Lz=None, x0=0.0, y0=0.0):

        self.dir = Path(work)

        if self.dir.exists():

            shutil.rmtree(str(self.dir))

        (self.dir / 'INPUT').mkdir(parents=True)

        (self.dir / 'OUTPUT').mkdir()

        self.nx, self.ny, self.nz = nx, ny, 1

        self.Lx = Lx

        self.Ly = Ly if Ly is not None else Lx / nx

        self.Lz = Lz if Lz is not None else self.Ly

        self.xn = linspace(x0, x0 + Lx, nx + 1)

        self.yn = linspace(y0, y0 + self.Ly, ny + 1)

        self.zn = [0.0, self.Lz]

        self.xc = [0.5 * (self.xn[i] + self.xn[i + 1]) for i in range(nx)]

        self.yc = [0.5 * (self.yn[j] + self.yn[j + 1]) for j in range(ny)]

        self.has_table = False

    @property

    def centres(self):

        """(x, y) of every cell centre, in the order the solution arrays use."""

        return [(x, y) for y in self.yc for x in self.xc]

    def cells(self, value):

        """Cell-centred field from a constant, a function of x, or a function of (x, y).

        The 2-D form is what the vortex case needs; a 1-D function is still broadcast

        across j, so every case written before y existed keeps working unchanged.

        """

        if callable(value):

            code = getattr(value, '__code__', None)

            if code is not None and code.co_argcount == 2:

                return [value(x, y) for y in self.yc for x in self.xc]

            return [value(x) for _ in range(self.ny) for x in self.xc]

        return [value] * (self.nx * self.ny)

    def particles(self, rho, u, v, w, T, n, families=1, scales=None):
        """Write condensed-phase initial conditions for one or more equal families."""
        names, values = [], []
        scale = scales if scales is not None else [1.0] * families
        if len(scale) != families:
            raise ValueError('scales must contain one value per family')

        for p in range(1, families + 1):
            names += ['%s%d' % (name, p)
                      for name in ('rp', 'up', 'vp', 'wp', 'Tp', 'np')]
            fields = [self.cells(f) for f in (rho, u, v, w, T, n)]
            # rho and n carry the loading, so scaling both leaves the radius alone.
            for iv in (0, 5):
                fields[iv] = [scale[p - 1] * x for x in fields[iv]]
            values += fields

        write_tec(self.dir / 'INPUT/ic.tec', names,
                  self.xn, self.yn, self.zn, values, zone='B1-CD')

    def families(self, *states):
        """Write one distinct MK state for each family, in family order."""
        if not states:
            raise ValueError('at least one family state is required')
        if any(len(state) != 6 for state in states):
            raise ValueError('each family state must contain rho,u,v,w,T,n')
        self.nfamilies = len(states)

        names = [
            '%s%d' % (name, p)
            for p in range(1, len(states) + 1)
            for name in ('rp', 'up', 'vp', 'wp', 'Tp', 'np')
        ]
        fields = [self.cells(f) for state in states for f in state]
        write_tec(self.dir / 'INPUT/ic.tec', names, self.xn, self.yn,
                  self.zn, fields, zone='B1-CD')

    def write_ic(self, names, fields):
        """Write ic.tec for any closure layout."""
        write_tec(self.dir / 'INPUT/ic.tec', names, self.xn, self.yn,
                  self.zn, [self.cells(f) for f in fields], zone='B1-CD')

    def phase(self, *materials):
        """Write phase.txt with one material/group line per material."""
        (self.dir / 'INPUT/phase.txt').write_text(
            '\n'.join(('condensed-dispersed phase',) + materials) + '\n')

    def gas(self, rho, u, v, w, T, R, gam, k, mu):

        """Write the frozen carrier phase. Its presence switches on one-way coupling."""

        write_tec(self.dir / 'INPUT/gas.tec',

                  ['rho', 'u', 'v', 'w', 'T', 'R', 'gam', 'k', 'mu', 'dt'],

                  self.xn, self.yn, self.zn,

                  [self.cells(f) for f in (rho, u, v, w, T, R, gam, k, mu, 0.0)], zone='B1-GAS')

    def boundaries(self, mode='extrapolation', inlets=None, code=402, mixture=True, g=0.0):
        """Write bc.txt, optionally with one inlet payload per family, under the inlet code ``code``
        (401: ``g`` the G of the cell)."""
        write_bc(self.dir / 'INPUT/bc.txt', self.nx, self.ny, self.nz,
                 mode, inlets, code, families=getattr(self, 'nfamilies', 1), mixture=mixture, g=g)

    def properties(self, Tmin, Tmax, cp, rho, **kw):
        """Write properties.dat and mark the case as table-backed."""
        self.has_table = True
        return write_properties(
            self.dir / 'INPUT/properties.dat', Tmin, Tmax, cp, rho, **kw)

    def properties_zones(self, Tmin, Tmax, zones, **kw):
        """Write properties.dat with one zone per material."""
        self.has_table = True
        return write_properties_zones(
            self.dir / 'INPUT/properties.dat', Tmin, Tmax, zones, **kw)

    def ini(self, t_end=None, iters=1000000000, cfl=0.8, rk='RK2',
            drag='Stokes', heat='Stokes', reconstruction='MUSCL',
            limiter='vanleer', rho_al=1000.0, cs=900.0, dt_max=None,
            physics=None, numerics=None, closures=('MK',)):
        numerics_ = {
            'time-scheme': rk,
            'cfl': cfl,
            'time-accurate': True,
            'space-reconstruction': reconstruction,
            'flux-limiter': limiter
        }
        if dt_max is not None:
            numerics_['dt-max'] = dt_max
        # numerics adds to or overrides the default [ICE-Numerics] keys.
        numerics_.update(numerics or {})

        phys = {
            'drag': drag,
            'heat-transfer': heat,
            'density': rho_al,
            'specific-heat': cs
        }
        if self.has_table:
            del phys['density'], phys['specific-heat']
        phys.update(physics or {})

        sections = {
            'ICE-Parameters': {
                'iter-threshold': iters,
                'time-threshold': t_end if t_end is not None else 1e30,
                'res-threshold': 0.0
            },
            'ICE-Numerics': numerics_
        }
        for p, closure in enumerate(closures, start=1):
            sections['ICE-Family%d' % p] = {'closure': closure}

        write_ini(self.dir / 'input.ini', {
            **sections,
            **material_sections(phys),
            'ICE-IO': {
                'ic-format': 'tecplot ascii',
                'sol-format': 'tecplot ascii',
                'shell-diter': 1000000000,
                'sol-diter': 1000000000,
                'res-diter': 1000000000
            }
        })

    def run(self, threads=1):

        run_ice(self.dir, threads)

        return read_solution(self.dir / 'OUTPUT/field.tec')



def run_ice(case_dir, threads=1):

    """Run the solver in case_dir. Raises if it fails, pointing at the log."""

    if not ICE_BIN.exists():

        raise SystemExit('[verification] no ICE binary at %s - build first' % ICE_BIN)

    env = dict(os.environ, OMP_NUM_THREADS=str(threads), KMP_STACKSIZE='100M',

               OMP_STACKSIZE='100M')

    with open(str(case_dir / 'log'), 'w') as out, open(str(case_dir / 'err'), 'w') as err:

        rc = subprocess.call([str(ICE_BIN)], cwd=str(case_dir), stdout=out, stderr=err, env=env)

    if rc != 0:

        raise RuntimeError('ICE failed (exit %d) in %s - see log and err there' % (rc, case_dir))



def try_run(rep, fn, *args, **kw):

    """fn(*args, **kw) with a failed ICE run recorded as a FAIL, so the legs after it still run.

    run_ice raises on a non-zero exit; a leg expected to fail on an older binary must not

    take the controls after it down with it. The FAIL line quotes ICE's first error line.

    Returns fn's result, or None when ICE failed.

    """

    try:

        return fn(*args, **kw)

    except RuntimeError as exc:

        why = ''

        where = re.search(r' in (.+) - see log and err there$', str(exc))

        if where:

            for name in ('log', 'err'):

                f = Path(where.group(1)) / name

                lines = f.read_text(errors='replace').splitlines() if f.exists() else []

                hits = [s.strip() for s in lines if re.search(r'ERROR|forrtl|severe|error stop', s)]

                if hits:

                    why = ': ' + hits[0]

                    break

        rep.check(False, str(exc) + why)

        return None



def read_solution(path, zone=0):
    """One zone (the first by default) of a Tecplot BLOCK output: {'time', 'nx', 'ny', 'names', 'var'[v][cell]}, the
    names without x, y, z. The header's names may be quoted or bare."""
    text = Path(path).read_text()
    head, *zones = re.split(r'^\s*ZONE', text, flags=re.IGNORECASE | re.MULTILINE)
    header, body = zones[zone].split('\n', 1)
    I, J, K = (int(re.search(r'\b%s\s*=\s*(\d+)' % a, header, re.IGNORECASE).group(1)) for a in 'IJK')
    stime = re.search(r'SOLUTIONTIME\s*=\s*([-+0-9.EDed]+)', header, re.IGNORECASE)
    values = [float(t) for t in body.split() if re.fullmatch(r'[-+0-9.Ee]+', t)]
    nn = I * J * K
    nc = (I - 1) * (J - 1) * max(1, K - 1)
    nvar = (len(values) - 3 * nn) // nc
    names = re.findall(r'"([^"]*)"', head) or head.split('=', 1)[-1].split()
    out = {'time': float(stime.group(1)) if stime else None,
           'nx': I - 1, 'ny': J - 1, 'names': names[3:],
           'var': [values[3 * nn + v * nc: 3 * nn + (v + 1) * nc] for v in range(nvar)]}
    return out



# ---------------------------------------------------------------------------

#  Reference physics - an independent implementation of what ICE integrates*

# ---------------------------------------------------------------------------

def drag_coefficient(law, Re, Ma, G, Tr):

    """Cd for each correlation ICE offers (Lib_Drag.f90)."""

    if law == 'Newton':

        return 0.45

    if law == 'Stokes':

        return 24.0 / (Re + TOLL)

    if law == 'Schlichting':

        return 24.0 / (Re + TOLL) * (1.0 + 3.0 * Re / 16.0)

    if law == 'Schiller-Naumann':

        return 24.0 / (Re + TOLL) * (1.0 + 0.15 * Re ** 0.687)

    if law == 'Wen-Yu':

        return 24.0 / (Re + TOLL) * (1.0 + 0.15 * Re ** 0.687) if Re <= 1000.0 else 0.43

    if law == 'Putnam':

        return 24.0 / (Re + TOLL) * (1.0 + Re ** (2.0 / 3.0) / 6.0) if Re < 1000.0 else 0.4392

    if law == 'Clift-Gauvin':

        return 24.0 / (Re + TOLL) * (1.0 + 0.15 * Re ** 0.687

                                     + 0.0175 * Re / (1.0 + 4.25e4 * Re ** (-1.16)))

    if law == 'Morsi-Alexander':

        for hi, a in ((0.1, (0.0, 24.0, 0.0)), (1.0, (3.69, 22.73, 0.0903)),

                      (10.0, (1.222, 29.1667, -3.8889)), (100.0, (0.6167, 46.5, -116.67)),

                      (1000.0, (0.3644, 98.33, -2778.0)), (5000.0, (0.357, 148.62, -4.75e4)),

                      (10000.0, (0.46, -490.546, 57.87e4))):

            if Re <= hi:

                a1, a2, a3 = a

                break

        else:

            a1, a2, a3 = 0.5191, -1662.5, 5.4167e6

        return a1 + a2 / (Re + TOLL) + a3 / (Re * Re + TOLL)

    if law == 'Carlson-Hoglund':

        Cd0 = drag_coefficient('Wen-Yu', Re, Ma, G, Tr)

        return Cd0 * (1.0 + math.exp(-0.427 / (Ma ** 4.63 + TOLL) - 3.0 / (Re ** 0.88 + TOLL))) \
                   / (1.0 + Ma / (Re + TOLL) * (3.82 + 1.28 * math.exp(-1.25 * Re / (Ma + TOLL))))

    if law == 'Henderson':

        if Ma <= 1.0:

            return _henderson_sub(Re, Ma, G, Tr)

        if Ma >= 1.75:

            return _henderson_sup(Re, Ma, G, Tr)

        Cd1 = _henderson_sub(Re, 1.00, G, Tr)

        Cd2 = _henderson_sup(Re, 1.75, G, Tr)

        return Cd1 + 4.0 / 3.0 * (Ma - 1.0) * (Cd2 - Cd1)

    if law in ('Crowe', 'Hermsen'):

        if law == 'Crowe':

            gfun = 10.0 ** (1.25 * (1.0 + math.tanh(0.77 * math.log10(Re + TOLL) - 1.92)))

            hfun = 2.3 + 1.7 * Tr ** 0.5 - 2.3 * math.tanh(1.17 * math.log10(Ma + TOLL))

        else:

            gfun = (1.0 + Re * (12.278 + 0.548 * Re)) / (1.0 + 11.278 * Re)

            hfun = 5.6 / (1.0 + Ma) + 1.7 * Tr ** 0.5

        Cd0 = drag_coefficient('Wen-Yu', Re, Ma, G, Tr)

        return 2.0 + (Cd0 - 2.0) * _exp(-3.07 * G ** 0.5 * Ma / (Re + TOLL) * gfun) \
                   + hfun / (Ma * G ** 0.5 + TOLL) * _exp(-Re / (2 * Ma + TOLL))

    raise ValueError('unknown drag law ' + law)



def _exp(x):

    """exp() that underflows to zero the way Fortran's does."""

    return math.exp(x) if x > -700.0 else 0.0



def _henderson_sub(Re, Ma, G, Tr):

    s = Ma * (0.5 * G) ** 0.5

    return 24.0 * (Re + s * (4.33 + (3.65 - 1.53 * Tr) / (1.0 + 0.353 * Tr)

                             * _exp(-0.247 * Re / (s + TOLL))) + TOLL) ** (-1.0) \
         + _exp(-0.5 * Ma / (Re ** 0.5 + TOLL)) \
           * ((4.5 + 0.38 * (0.03 * Re + 0.48 * Re ** 0.5)) / (1.0 + 0.03 * Re + 0.48 * Re ** 0.5)

              + 0.1 * Ma ** 2 + 0.2 * Ma ** 8) \
         + 0.6 * s * (1.0 - _exp(-Ma / (Re + TOLL)))



def _henderson_sup(Re, Ma, G, Tr):

    return (0.9 + 0.34 / (Ma ** 2 + TOLL)

            + 1.86 * (Ma / (Re + TOLL)) ** 0.5 * (2.0 + 2.0 / (Ma ** 2 * 0.5 * G + TOLL)

                                                  + 1.058 / (Ma * (0.5 * G) ** 0.5 + TOLL) * Tr ** 0.5)

            - 1.0 / (Ma ** 4 * G ** 2 * 0.25 + TOLL)) / (1.0 + 1.86 * (Ma / (Re + TOLL)) ** 0.5)



def nusselt(law, Re, Pr, Ma):

    """Nu for each correlation ICE offers (Lib_Heat.f90)."""

    if law == 'Stokes':

        return 2.0

    if law == 'JAXA1':

        return 2.5 * Re ** 0.15 + 0.04 * Re

    if law == 'JAXA2':

        return 2.0 + 0.37 * Re ** 0.6 * Pr ** (1.0 / 3.0)

    if law == 'JAXA3':

        return 2.0 + 0.459 * Re ** 0.55 * Pr ** (1.0 / 3.0)

    if law == 'JAXA4':

        return 1.0 / (1.0 / (2.0 + 0.654 * Re ** 0.5 * Pr ** 0.5) + 3.42 * Ma / (Re * Pr))

    if law == 'Ranz-Marshall':

        return 2.0 + 0.6 * Re ** 0.5 * Pr ** (1.0 / 3.0)

    if law == 'Kavanau-Drake':

        Nu = 2.0 + 0.459 * Re ** 0.55 * Pr ** 0.33

        return Nu / (1.0 + 3.42 * Ma / (Re * Pr + TOLL) * Nu)

    raise ValueError('unknown heat law ' + law)



class Physics(object):

    """The uniform gas and particle cloud shared by the relaxation cases.

    ICE has no volume fraction: the state is the bulk density rho_p = alpha * rho_al

    and the number density n, from which it recovers the particle radius. The values

    here are chosen so that radius comes back as dp/2.

    """

    def __init__(self, rho_g=1.2, ug=10.0, vg=0.0, Tg=300.0, R=287.05, gam=1.4,

                 mu=1.8e-5, kg=0.026, rho_al=1000.0, cs=900.0, dp=1.0e-4, alpha=1.0e-3):

        self.rho_g, self.ug, self.vg, self.Tg = rho_g, ug, vg, Tg

        self.R, self.gam, self.mu, self.kg = R, gam, mu, kg

        self.rho_al, self.cs, self.dp, self.alpha = rho_al, cs, dp, alpha

        self.rp = 0.5 * dp

        self.rho_p = alpha * rho_al

        self.n = self.rho_p / (rho_al * (4.0 / 3.0) * math.pi * self.rp ** 3)

        self.Pr = gam / (gam - 1.0) * R * mu / kg

        self.sound = math.sqrt(gam * R * Tg)

    @property

    def tau_stokes(self):

        """rho_al * dp^2 / (18 mu): the Stokes relaxation time."""

        return self.rho_al * self.dp ** 2 / (18.0 * self.mu)

    @property

    def tau_thermal(self):

        """rho_al * cs * dp^2 / (12 kg): thermal relaxation at Nu = 2."""

        return self.rho_al * self.cs * self.dp ** 2 / (12.0 * self.kg)

    def tau_drag(self, law, slip, Tp):

        """ICE's relaxation time: 8 rho_al Rp / (3 rho_g Cd |du|), as in Mod_Sources."""

        Re = 2.0 * self.rho_g * self.rp * abs(slip) / self.mu

        Ma = abs(slip) / self.sound

        Cd = drag_coefficient(law, Re, Ma, self.gam, Tp / self.Tg)

        return 8.0 * self.rho_al * self.rp / (3.0 * self.rho_g * Cd * abs(slip) + 1.0e-20)

    def heat_rate(self, law, slip, Tp):

        """dT/dt from ICE's convective exchange term, 2 Nu k pi Rp n (Tg - Tp) / (rho_p cs)."""

        Re = 2.0 * self.rho_g * self.rp * abs(slip) / self.mu

        Ma = abs(slip) / self.sound

        Nu = nusselt(law, Re, self.Pr, Ma)

        return 2.0 * Nu * self.kg * math.pi * self.rp * self.n * (self.Tg - Tp) \
            / (self.rho_p * self.cs)

    def reference(self, t_end, drag='Stokes', heat='Stokes', up0=0.0, Tp0=None, steps=5000):

        """Integrate the (u, T) relaxation ODE with RK4 - the reference solution."""

        Tp0 = self.Tg if Tp0 is None else Tp0

        h = t_end / steps

        u, T = up0, Tp0

        def rhs(u, T):

            slip = self.ug - u

            return (slip / self.tau_drag(drag, slip, T), self.heat_rate(heat, slip, T))

        for _ in range(steps):

            k1 = rhs(u, T)

            k2 = rhs(u + 0.5 * h * k1[0], T + 0.5 * h * k1[1])

            k3 = rhs(u + 0.5 * h * k2[0], T + 0.5 * h * k2[1])

            k4 = rhs(u + h * k3[0], T + h * k3[1])

            u += h / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])

            T += h / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])

        return u, T



        # ---------------------------------------------------------------------------

        #  Reporting*

        # ---------------------------------------------------------------------------

def observed_order(errors, sizes):

    """Order between consecutive refinements: log(e1/e2) / log(h1/h2)."""

    out = []

    for i in range(len(errors) - 1):

        if errors[i + 1] <= 0.0:

            out.append(float('inf'))

        else:

            out.append(math.log(errors[i] / errors[i + 1]) / math.log(float(sizes[i + 1]) / sizes[i]))

    return out



class Report(object):

    """Collects checks and turns them into one PASS/FAIL line and an exit code."""

    def __init__(self, title):

        self.title = title

        self.failures = 0

    def check(self, ok, text):

        print('   %s %s' % ('OK  ' if ok else 'FAIL', text))

        if not ok:

            self.failures += 1

        return ok

    def close(self, work=None):

        result = '%sPASS%s' % (GREEN, RESET) if not self.failures else '%sFAIL%s' % (RED, RESET)

        print('%-36s -->  %s' % (self.title, result))

        if self.failures == 0 and work is not None and os.environ.get('ICE_KEEP_WORK') is None:

            shutil.rmtree(str(work), ignore_errors=True)

        sys.exit(1 if self.failures else 0)
