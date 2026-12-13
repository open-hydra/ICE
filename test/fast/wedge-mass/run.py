"""Fast test: no mass crosses the side faces of an axisymmetric wedge, with the flow moving off the axis.

On a wedge one cell thick (side faces 5 and 6 carry 200) the neighbouring wedges are the cell turned about the x
axis, so what enters through one side face leaves through the other: the faces exchange no mass. Pinned on a ring
of drops in a wedge closed on every other face (300), moving away from the axis at v = 10 r, no swirl, RK3 and
MUSCL (van Leer), time-accurate to t = 0.1 (the ring doubles its radius):

  IG, AG   1 and 2 degrees: the mass in the wedge keeps its initial value to 1e-12. A flux of the side faces
           reconstructed across the turned images, component by component in the frame of the mesh, is not the
           same on the two faces of a cell, and lost 1.3e-5 of the mass at 1 degree, 5.3e-5 at 2 (the square of the
           angle). Axis/IG and Axis/AG could not see it: a cloud at rest has nothing to turn.
  AG cold  the same at P/rho = 1e-8, 1 degree: the run ends normally, mass to 1e-12.
  MK       1 degree: mass to 1e-12 (a pressureless cloud without swirl has no flux through the side faces).
Every AG leg also checks the tensor P realisable in every cell at the end, frame-invariantly: its least eigenvalue at
least -1e-12 of its trace (ICE's own check reads the diagonal only).
"""
import math
import os

import numpy as np
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'verification'))
from common import ICE_BIN, Report, read_solution, write_ini  # noqa: E402

WORK = Path(__file__).resolve().parent / 'work'
NX, NR, LX, R, R0AX = 2, 50, 0.004, 0.1, 1e-8   # cells along x and r, length along x, outer radius, axis row [m]
RC, SIG, FLOOR, VR = 0.02, 0.005, 1e-10, 10.0     # ring radius and width [m], floor [kg/m3], v = VR r [1/s]
RHOM, RP, T0 = 2000.0, 1e-5, 300.0
TOL = 1e-12


def write_case(work, closure, deg, theta):
    """The ring on a wedge of deg degrees about x, symmetric about z = 0."""
    if work.exists():
        shutil.rmtree(str(work))
    (work / 'INPUT').mkdir(parents=True)
    (work / 'OUTPUT').mkdir()
    xn = [LX * i / NX for i in range(NX + 1)]
    rn = [R0AX + (R - R0AX) * j / NR for j in range(NR + 1)]
    th = [-0.5 * math.radians(deg), 0.5 * math.radians(deg)]
    ncell = NX * NR
    rc = [0.5 * (rn[j] + rn[j + 1]) for j in range(NR) for _ in range(NX)]
    rho = [FLOOR + math.exp(-((r - RC) / SIG) ** 2) for r in rc]
    v = [VR * r * math.cos(0.5 * math.radians(deg)) for r in rc]   # the cell centre lies at y = r cos(deg/2)
    zero = [0.0] * ncell
    n = [a / (4.0 / 3.0 * math.pi * RP ** 3 * RHOM) for a in rho]
    names, cells = ['rho', 'u', 'v', 'w'], [rho, zero, v, zero]
    if closure == 'IG':
        names += ['P']
        cells += [[a * theta for a in rho]]
    elif closure == 'AG':
        names += ['P11', 'P12', 'P13', 'P22', 'P23', 'P33']
        cells += [[a * theta for a in rho], zero, zero, [a * theta for a in rho], zero, [a * theta for a in rho]]
    names += ['T', 'n']
    cells += [[T0] * ncell, n]
    lines = [' VARIABLES ="x" "y" "z" ' + ' '.join('"%s"' % a for a in names),
             ' ZONE  T = B1, I=%d, J=%d, K=2, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED)'
             % (NX + 1, NR + 1, 3 + len(names))]
    lines += [' %.17E' % x for _ in th for _ in rn for x in xn]
    lines += [' %.17E' % (r * math.cos(t)) for t in th for r in rn for _ in xn]
    lines += [' %.17E' % (r * math.sin(t)) for t in th for r in rn for _ in xn]
    for c in cells:
        lines += [' %.17E' % a for a in c]
    (work / 'INPUT/ic.tec').write_text('\n'.join(lines) + '\n')
    rows = []
    for f, ii, jj in ((1, [1], range(1, NR + 1)), (2, [NX], range(1, NR + 1)),
                      (3, range(1, NX + 1), [1]), (4, range(1, NX + 1), [NR]),
                      (5, range(1, NX + 1), range(1, NR + 1)), (6, range(1, NX + 1), range(1, NR + 1))):
        rows += ['%8d%8d%8d%8d%8d%8d' % (1, i, j, 1, f, 200 if f >= 5 else 300) for j in jj for i in ii]
    (work / 'INPUT/bc.txt').write_text('\n'.join(rows) + '\n')
    (work / 'INPUT/phase.txt').write_text('condensed-dispersed phase\nA 1\n')
    write_ini(work / 'input.ini', {
        'ICE-Parameters': {'time-threshold': 0.1},
        'ICE-Numerics': {'time-scheme': 'RK3', 'cfl': 0.5, 'time-accurate': True,
                         'space-reconstruction': 'MUSCL', 'flux-limiter': 'vanleer'},
        'ICE-Physics': {'drag': 'NoDrag', 'heat-transfer': 'NoHeat'},
        'ICE-Phase': {'density': RHOM, 'specific-heat': 1000.0},
        'ICE-Family1': {'closure': closure},
        'ICE-IO': {'ic-format': 'tecplot ascii', 'sol-format': 'tecplot ascii', 'shell-diter': 100000}})
    return rn


def mass(rho, rn):
    """sum rho V over the cells, V in proportion to (r2^2 - r1^2) (the same factor for every cell)."""
    return sum(rho[j * NX + i] * (rn[j + 1] ** 2 - rn[j] ** 2) for j in range(NR) for i in range(NX))


def run(work):
    """Exit code and log of ICE in work."""
    if not ICE_BIN.exists():
        raise SystemExit('[fast] no ICE binary at %s -- build first' % ICE_BIN)
    with open(str(work / 'log'), 'w') as out:
        rc = subprocess.call([str(ICE_BIN)], cwd=str(work), stdout=out, stderr=subprocess.STDOUT,
                             env=dict(os.environ, OMP_NUM_THREADS='1', KMP_STACKSIZE='100M'))
    return rc, (work / 'log').read_text(errors='replace')


def main():
    r = Report('Wedge mass')
    legs = [('IG', 1.0, 1e-4, 'IG'), ('IG', 2.0, 1e-4, 'IG'), ('AG', 1.0, 1e-4, 'AG'), ('AG', 2.0, 1e-4, 'AG'),
            ('AG', 1.0, 1e-8, 'AG cold'), ('MK', 1.0, 0.0, 'MK')]
    for closure, deg, theta, label in legs:
        work = WORK / ('%s-%g' % (label.replace(' ', '-'), deg))
        rn = write_case(work, closure, deg, theta)
        rc, log = run(work)
        if not r.check(rc == 0, '%s %g deg: the run ends normally (exit %d)' % (label, deg, rc)):
            continue
        ic = read_solution(work / 'INPUT/ic.tec')
        sol = read_solution(work / 'OUTPUT/field.tec')
        m0 = mass(ic['var'][ic['names'].index('rho')], rn)
        m1 = mass(sol['var'][sol['names'].index('rho_p1')], rn)
        dv = max(sol['var'][sol['names'].index('v_p1')])
        r.check(abs(m1 / m0 - 1.0) <= TOL, '%s %g deg: mass M/M0 - 1 = %+.3e (<= %g; the ring moved out, max v %.3f '
                'm/s)' % (label, deg, m1 / m0 - 1.0, TOL, dv))
        if closure == 'AG':
            g = lambda nm: np.array(sol['var'][sol['names'].index(nm + '_p1')])  # noqa: E731
            P = np.stack([np.stack([g('P11'), g('P12'), g('P13')], -1), np.stack([g('P12'), g('P22'), g('P23')], -1),
                          np.stack([g('P13'), g('P23'), g('P33')], -1)], -2)
            lam = float(np.min(np.linalg.eigvalsh(P)[:, 0] / np.trace(P, axis1=1, axis2=2)))
            r.check(lam >= -1e-12, '%s %g deg: the tensor realisable in every cell, least eigenvalue over trace %+.3e '
                    '(>= -1e-12)' % (label, deg, lam))

    r.close(WORK)


if __name__ == '__main__':
    main()
