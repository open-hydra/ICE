"""Fast test: drops driven into a symmetry face (300) that is not along x, y or z do not cross it.

A planar square box (20 x 20 cells over 0.04 x 0.04 m, one cell in z), its four sides 300, turned about z by 30
degrees (and 0, the control). A blob of drops (peak density 1, width 0.006 m, a floor of 1e-10, centred at 0.55 of the
box's height) moves obliquely onto face 4: in the box's frame its velocity is (0.5, 1) m/s times a Gaussian twice as
wide as the blob, so that the velocity has slopes and a component along the wall, where a mirror is no mere change of
sign of each Cartesian component. NoDrag, NoHeat, RK3, CFL 0.5, to t = 0.03 s: it reaches the wall at about 0.015 s and
piles against it. Per closure, MK (pressureless), IG and AG (P = 0.5 rho, the AG tensor isotropic):
  turned     30 degrees, MUSCL with van Leer: the mass kept to 1e-13 of itself. RED when a mirror face's two states
             are reconstructed independently, each limited component by component in the frame of the mesh: their
             normal velocities do not cancel on a turned face and the drops cross it (MK -1.2e-3 of the mass, IG
             -5.0e-4, AG -3.0e-7)
  control    0 degrees, MUSCL: kept to 1e-13 (faces along x and y: the two reconstructions mirror each other)
  first      30 degrees, first order: kept to 1e-13 (the ghost is the cell mirrored: so is the face's ghost side)
  frame      IG and AG: the momentum along the box's axis at the end over the initial, of the turned box against the
             control's, within 5e-3: the wall reflects the cloud as it does in the control (measured 1.0e-3 and 1.2e-3;
             the rest is the limiter's frame inside the box)
  AG         every AG leg: the tensor P realisable in every cell at the end, its least eigenvalue at least -1e-12 of its
             trace (frame-invariant: ICE's check reads the diagonal only; at P = 0.1 rho the turned box ends with a
             least eigenvalue of -1.7e-2 of the trace where the control keeps +3.3e-3, with or without this fix)
ICE_BIN selects the binary; ICE_KEEP_WORK keeps work/ after a pass."""
import math
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'verification'))
from common import Report, read_solution, run_ice, try_run, write_ini  # noqa: E402

WORK = HERE / 'work'
N, L, H = 20, 0.04, 1e-3
RHO0, SIG, FLOOR, XC, YC, V = 1.0, 0.006, 1e-10, 0.5, 0.55, 1.0
PRHO, RHOM, RP, T0, TEND = 0.5, 2000.0, 1e-5, 300.0, 0.03
BOUND = 1e-13


def turn(a, b, deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return c * a - s * b, s * a + c * b


def build(name, closure, deg, recon):
    """The turned box: nodes, the cells' density and velocity, bc.txt, input.ini"""
    d = WORK / name
    if d.exists():
        shutil.rmtree(str(d))
    (d / 'INPUT').mkdir(parents=True)
    (d / 'OUTPUT').mkdir()
    xi = np.linspace(0.0, L, N + 1)
    A, B, Zn = np.meshgrid(xi, xi, [-0.5 * H, 0.5 * H], indexing='ij')
    X, Y = turn(A, B, deg)
    ac = 0.5 * (xi[1:] + xi[:-1])
    Ac, Bc = np.meshgrid(ac, ac, indexing='ij')
    rho = FLOOR + RHO0 * np.exp(-((Ac - XC * L) ** 2 + (Bc - YC * L) ** 2) / SIG ** 2)
    vb = V * np.exp(-((Ac - XC * L) ** 2 + (Bc - YC * L) ** 2) / (2.0 * SIG) ** 2)
    u, v = turn(0.5 * vb, vb, deg)
    one = np.ones(rho.shape)
    n = rho / (4.0 / 3.0 * math.pi * RP ** 3 * RHOM)
    names, cells = ['rho', 'u', 'v', 'w'], [rho, u, v, 0.0 * one]
    if closure == 'IG':
        names.append('P')
        cells.append(PRHO * rho)
    elif closure == 'AG':
        names += ['P11', 'P12', 'P13', 'P22', 'P23', 'P33']
        cells += [PRHO * rho, 0.0 * one, 0.0 * one, PRHO * rho, 0.0 * one, PRHO * rho]
    names += ['T', 'n']
    cells += [T0 * one, n]
    lines = [' VARIABLES ="x" "y" "z" ' + ' '.join('"%s"' % a for a in names),
             ' ZONE  T = B1, I=%d, J=%d, K=2, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED)'
             % (N + 1, N + 1, 3 + len(names))]
    for c in (X, Y, Zn):
        lines += [' %.17E' % a for a in c.ravel(order='F')]
    for c in cells:
        lines += [' %.17E' % a for a in c.ravel(order='F')]
    (d / 'INPUT/ic.tec').write_text('\n'.join(lines) + '\n')
    rows = []
    for f, ii, jj in ((1, [1], range(1, N + 1)), (2, [N], range(1, N + 1)), (3, range(1, N + 1), [1]),
                      (4, range(1, N + 1), [N]), (5, range(1, N + 1), range(1, N + 1)),
                      (6, range(1, N + 1), range(1, N + 1))):
        for j in jj:
            for i in ii:
                rows.append('%8d%8d%8d%8d%8d%8d' % (1, i, j, 1, f, 300 if f <= 4 else 0))
    (d / 'INPUT/bc.txt').write_text('\n'.join(rows) + '\n')
    (d / 'INPUT/phase.txt').write_text('condensed-dispersed phase\nA 1\n')
    write_ini(d / 'input.ini', {
        'ICE-Parameters': {'time-threshold': TEND},
        'ICE-Numerics': {'time-scheme': 'RK3', 'cfl': 0.5, 'time-accurate': True, 'space-reconstruction': recon,
                         'flux-limiter': 'vanleer'},
        'ICE-Physics': {'drag': 'NoDrag', 'heat-transfer': 'NoHeat'},
        'ICE-Phase': {'density': RHOM, 'specific-heat': 1000.0},
        'ICE-Family1': {'closure': closure},
        'ICE-IO': {'ic-format': 'tecplot ascii', 'sol-format': 'tecplot ascii', 'shell-diter': 100000}})
    return d


def leg(rep, closure, deg, recon, label):
    """Run one leg; (mass change, momentum along the box's axis over the initial one, least eigenvalue over trace)"""
    d = build('%s-%s-%g-%s' % (label, closure, deg, recon), closure, deg, recon)
    if try_run(rep, lambda: run_ice(d) or True) is None:
        return None
    s0, s1 = read_solution(d / 'INPUT/ic.tec'), read_solution(d / 'OUTPUT/field.tec')
    g0 = lambda nm: np.array(s0['var'][s0['names'].index(nm)])  # noqa: E731
    g1 = lambda nm: np.array(s1['var'][s1['names'].index(nm + '_p1')])  # noqa: E731
    m0, m1 = g0('rho').sum(), g1('rho').sum()
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    p0 = (g0('rho') * (-s * g0('u') + c * g0('v'))).sum()
    p1 = (g1('rho') * (-s * g1('u') + c * g1('v'))).sum()
    lam = None
    if closure == 'AG':
        P = np.array([[g1('P11'), g1('P12'), g1('P13')], [g1('P12'), g1('P22'), g1('P23')],
                      [g1('P13'), g1('P23'), g1('P33')]]).transpose(2, 0, 1)
        lam = min(np.linalg.eigvalsh(P[m]).min() / np.trace(P[m]) for m in range(P.shape[0]))
    return m1 / m0 - 1.0, p1 / p0, lam


def main():
    rep = Report('Mirror turned')
    WORK.mkdir(parents=True, exist_ok=True)
    for closure in ('MK', 'IG', 'AG'):
        out = {}
        for label, deg, recon in (('turned', 30.0, 'MUSCL'), ('control', 0.0, 'MUSCL'), ('first', 30.0, 'first-order')):
            r = leg(rep, closure, deg, recon, label)
            out[label] = r
            if r is None:
                continue
            rep.check(abs(r[0]) <= BOUND, '%s %s (%g deg, %s): mass M/M0 - 1 = %+.3e (bound %.0e)'
                      % (closure, label, deg, recon, r[0], BOUND))
            if closure == 'AG':
                rep.check(r[2] >= -1e-12, 'AG %s: the tensor realisable in every cell, least eigenvalue over trace '
                          '%+.3e (>= -1e-12)' % (label, r[2]))
        if closure != 'MK' and out.get('turned') and out.get('control'):
            a, b = out['turned'][1], out['control'][1]
            rep.check(abs(a - b) <= 5e-3, '%s frame: momentum along the box axis at the end over the initial, turned '
                      '%+.4f, control %+.4f (within 5e-3)' % (closure, a, b))
    rep.close(WORK)


if __name__ == '__main__':
    main()
