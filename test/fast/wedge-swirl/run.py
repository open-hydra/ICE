"""Fast test: the swirl on an axisymmetric wedge is integrated, MK and IG; AG keeps it frozen.

The side faces of a wedge one cell thick (200 on faces 5 and 6) take the neighbouring wedges, the cell turned about
the x axis: the swirl w of an MK or IG family is carried, and the flux of the side faces, the cell's own state turned
into each face, gives the centrifugal and Coriolis terms. Pinned on:

  ring     a ring of drops in solid-body rotation, w = Omega r, no gas, no drag, in a wedge of one degree closed on
           every other face (300), RK3 and MUSCL (van Leer), time-accurate to Omega t = 1. Every drop keeps its
           Cartesian velocity, so the radial map is r = r0 s, s^2 = 1 + (Omega t)^2: the density is rho0(r/s)/s^2,
           <r^2> = s^2 <r0^2>, and the angular momentum L = sum m r w is conserved. MK and IG (P/rho = 1e-4, a cold
           cloud) at nr 50: the mass to 1e-12, L and <r^2> to the truncation error of nr 50 (measured MK 2.5e-3, IG
           3.3e-3 for L; tolerance 1e-2). MK at nr 25, 50 and 100: the L1 error of the density against the ballistic
           solution falls at an order of at least 1.3 between each pair, the error of L at least 0.9.
  AG       the same ring with AG (P/rho = 1e-4, P13 = P23 = 0.1 P11): the set-up says the AG swirl is set to zero
           and not integrated, and at the end w, P13 and P23 are 0 in every cell, the mass kept to 1e-12, and the
           tensor realisable in every cell (least eigenvalue at least -1e-12 of the trace; ICE's own check reads the
           diagonal only). An AG cloud turned about the axis ended with tensors that are not realisable (a negative
           eigenvalue in half the cells of this ring), so the AG swirl stays frozen on a wedge, by closure.
  dt       MK at nr 50 with dt-max out of the way: the ring moves only around the axis at the start, which no
           resolved direction sees, so the step follows the turning rate |w| / r of the cell and the swirl as a
           speed along the resolved directions (compute_dt): the run ends normally, the mass to 1e-12, L to 1e-2,
           the density finite and below twice the initial peak.
  thin     a cloud at rest (rho = 1, P = 1) with its w seeded at 1e-6 of the signal speed in a pattern over 16 x 8
           cells, RK2 at cfl 0.8, dt-max out of the way, to t = 0.1 s (about 170 steps), on a wedge of 0.01 degree
           and on one of 1 degree with the same meridional mesh (IG): the swirl is carried (max |w| on the 1-degree
           wedge at least 0.1 of the seed; the in-plane fluxes diffuse the pattern), and the two wedges agree to 1e-3
           of the seed in u, v, w: the side faces' flux turns the state and does not depend on how thin the wedge is.
           Between mirror images w had the mode dw/dt = -2 a w / dz, about 2e6 /s at r = 0.01 m on the thin wedge, a
           thousand times the stability bound of RK2 at this step. AG has no thin leg: its swirl is frozen on a wedge.
"""
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'verification'))
from common import ICE_BIN, Report, read_solution, write_ini  # noqa: E402

WORK = Path(__file__).resolve().parent / 'work'
NX, LX, R, R0AX = 2, 0.004, 0.1, 1e-8              # cells along x, length along x, outer radius, axis row [m]
OMEGA, RC, SIG, FLOOR = 10.0, 0.02, 0.005, 1e-10   # rotation [1/s], ring radius and width [m], floor [kg/m3]
RHOM, RP, T0 = 2000.0, 1e-5, 300.0
TEND = 1.0 / OMEGA
THIN_EPS, THIN_T = 1e-6, 0.1                       # thin leg: seed [of the signal speed], end time [s]


def nodes_lines(xn, rn, deg):
    th = [-0.5 * math.radians(deg), 0.5 * math.radians(deg)]
    out = [' %.17E' % x for _ in th for _ in rn for x in xn]
    out += [' %.17E' % (r * math.cos(t)) for t in th for r in rn for _ in xn]
    out += [' %.17E' % (r * math.sin(t)) for t in th for r in rn for _ in xn]
    return out


def write_common(work, xn, rn, names, cells, numerics, params, closure):
    if work.exists():
        shutil.rmtree(str(work))
    (work / 'INPUT').mkdir(parents=True)
    (work / 'OUTPUT').mkdir()
    nx, nr = len(xn) - 1, len(rn) - 1
    lines = [' VARIABLES ="x" "y" "z" ' + ' '.join('"%s"' % a for a in names),
             ' ZONE  T = B1, I=%d, J=%d, K=2, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED)'
             % (nx + 1, nr + 1, 3 + len(names))]
    lines += numerics.pop('nodes')
    for c in cells:
        lines += [' %.17E' % a for a in c]
    (work / 'INPUT/ic.tec').write_text('\n'.join(lines) + '\n')
    rows = []
    for f, ii, jj in ((1, [1], range(1, nr + 1)), (2, [nx], range(1, nr + 1)),
                      (3, range(1, nx + 1), [1]), (4, range(1, nx + 1), [nr]),
                      (5, range(1, nx + 1), range(1, nr + 1)), (6, range(1, nx + 1), range(1, nr + 1))):
        rows += ['%8d%8d%8d%8d%8d%8d' % (1, i, j, 1, f, 200 if f >= 5 else 300) for j in jj for i in ii]
    (work / 'INPUT/bc.txt').write_text('\n'.join(rows) + '\n')
    (work / 'INPUT/phase.txt').write_text('condensed-dispersed phase\nA 1\n')
    write_ini(work / 'input.ini', {
        'ICE-Parameters': params, 'ICE-Numerics': numerics,
        'ICE-Physics': {'drag': 'NoDrag', 'heat-transfer': 'NoHeat'},
        'ICE-Phase': {'density': RHOM, 'specific-heat': 1000.0},
        'ICE-Family1': {'closure': closure},
        'ICE-IO': {'ic-format': 'tecplot ascii', 'sol-format': 'tecplot ascii', 'shell-diter': 100000}})


def closure_cells(closure, rho, u, v, w, theta, shear=None):
    zero = [0.0] * len(rho)
    names, cells = ['rho', 'u', 'v', 'w'], [rho, u, v, w]
    if closure == 'IG':
        names += ['P']
        cells += [[a * theta for a in rho]]
    elif closure == 'AG':
        s = shear or zero
        names += ['P11', 'P12', 'P13', 'P22', 'P23', 'P33']
        cells += [[a * theta for a in rho], zero, s, [a * theta for a in rho], s, [a * theta for a in rho]]
    names += ['T', 'n']
    cells += [[T0] * len(rho), [a / (4.0 / 3.0 * math.pi * RP ** 3 * RHOM) for a in rho]]
    return names, cells


def ring_case(work, closure, nr, theta, dtmax=None, deg=1.0, shear=0.0):
    """The ring in solid-body rotation (AG: P13 = P23 = shear P11); returns the node radii and the cell-centre radii
    (azimuth 0)."""
    xn = [LX * i / NX for i in range(NX + 1)]
    rn = [R0AX + (R - R0AX) * j / nr for j in range(nr + 1)]
    rc = [0.5 * (rn[j] + rn[j + 1]) * math.cos(0.5 * math.radians(deg)) for j in range(nr) for _ in range(NX)]
    rho = [FLOOR + math.exp(-((r - RC) / SIG) ** 2) for r in rc]
    zero = [0.0] * len(rc)
    names, cells = closure_cells(closure, rho, zero, zero, [OMEGA * r for r in rc], theta,
                                 shear=[shear * theta * a for a in rho] if shear else None)
    numerics = {'time-scheme': 'RK3', 'cfl': 0.5, 'time-accurate': True, 'space-reconstruction': 'MUSCL',
                'flux-limiter': 'vanleer', 'nodes': nodes_lines(xn, rn, deg)}
    if dtmax is not None:
        numerics['dt-max'] = dtmax
    write_common(work, xn, rn, names, cells, numerics, {'time-threshold': TEND}, closure)
    return rn, rc


def moments(sol, rn, rc, suffix):
    rho = sol['var'][sol['names'].index('rho' + suffix)]
    w = sol['var'][sol['names'].index('w' + suffix)]
    vol = [rn[j + 1] ** 2 - rn[j] ** 2 for j in range(len(rn) - 1) for _ in range(NX)]
    m = [a * b for a, b in zip(rho, vol)]
    M = sum(m)
    return M, sum(a * r * b for a, r, b in zip(m, rc, w)), sum(a * r * r for a, r in zip(m, rc)) / M, rho, vol


def run(work):
    """Exit code and log of ICE in work."""
    if not ICE_BIN.exists():
        raise SystemExit('[fast] no ICE binary at %s -- build first' % ICE_BIN)
    with open(str(work / 'log'), 'w') as out:
        rc = subprocess.call([str(ICE_BIN)], cwd=str(work), stdout=out, stderr=subprocess.STDOUT,
                             env=dict(os.environ, OMP_NUM_THREADS='1', KMP_STACKSIZE='100M'))
    return rc, (work / 'log').read_text(errors='replace')


def ring_leg(r, label, closure, nr, theta, dtmax=None):
    """Runs one ring; returns (dM, dL, dr2, L1) or None."""
    work = WORK / label
    rn, rc = ring_case(work, closure, nr, theta, dtmax)
    rc_, log = run(work)
    if not r.check(rc_ == 0, '%s: the run ends normally (exit %d)' % (label, rc_)):
        return None
    sol = read_solution(work / 'OUTPUT/field.tec')
    ic = read_solution(work / 'INPUT/ic.tec')
    M0, L0, r20, _, _ = moments(ic, rn, rc, '')
    M1, L1, r21, rho, vol = moments(sol, rn, rc, '_p1')
    s2 = 1.0 + (OMEGA * sol['time']) ** 2
    s = math.sqrt(s2)
    exact = [FLOOR / s2 + math.exp(-((x / s - RC) / SIG) ** 2) / s2 for x in rc]
    l1 = sum(abs(a - b) * v for a, b, v in zip(rho, exact, vol)) / sum(b * v for b, v in zip(exact, vol))
    return M1 / M0 - 1.0, L1 / L0 - 1.0, r21 / r20 / s2 - 1.0, l1, max(rho)


def ag_frozen_leg(r):
    """The ring with AG: its swirl and shear set to zero at set-up and not integrated."""
    import numpy as np
    work = WORK / 'ring-AG-50'
    rn, rc = ring_case(work, 'AG', 50, 1e-4, shear=0.1)
    rc_, log = run(work)
    if not r.check(rc_ == 0, 'ring AG: the run ends normally (exit %d)' % rc_):
        return
    r.check('AG: swirl not integrated on a wedge: the tensor is not kept realisable with swirl' in log,
            'ring AG: the set-up says the AG swirl is not integrated on a wedge, and why')
    sol = read_solution(work / 'OUTPUT/field.tec')
    g = lambda nm: np.array(sol['var'][sol['names'].index(nm + '_p1')])  # noqa: E731
    r.check(all(np.all(g(nm) == 0.0) for nm in ('w', 'P13', 'P23')),
            'ring AG: w, P13 and P23 are 0 in every cell at the end (max |w| %.1e, |P13| %.1e, |P23| %.1e)'
            % tuple(np.abs(g(nm)).max() for nm in ('w', 'P13', 'P23')))
    M0, _, _, _, _ = moments(read_solution(work / 'INPUT/ic.tec'), rn, rc, '')
    M1, _, _, _, _ = moments(sol, rn, rc, '_p1')
    r.check(abs(M1 / M0 - 1.0) <= 1e-12, 'ring AG: mass M/M0 - 1 = %+.3e (<= 1e-12)' % (M1 / M0 - 1.0))
    P = np.stack([np.stack([g('P11'), g('P12'), g('P13')], -1), np.stack([g('P12'), g('P22'), g('P23')], -1),
                  np.stack([g('P13'), g('P23'), g('P33')], -1)], -2)
    low, tr = np.linalg.eigvalsh(P)[:, 0], np.trace(P, axis1=1, axis2=2)
    r.check(bool(np.all(low >= -1e-12 * tr)), 'ring AG: the tensor realisable in every cell, least eigenvalue over '
            'trace %+.3e (>= -1e-12)' % float(np.min(low / np.maximum(tr, 1e-300))))


def thin_run(closure, deg):
    """A cloud at rest, rho = 1, P = 1, its w seeded at THIN_EPS of the signal speed in a pattern set by the cell
    indices, on a wedge of deg degrees; returns (exit code, initial w, solution)."""
    nx, nr, L = 16, 8, 0.04
    xn = [L * i / nx for i in range(nx + 1)]
    rn = [R0AX + (L / 2 - R0AX) * j / nr for j in range(nr + 1)]
    sd = [THIN_EPS * math.sin(2 * math.pi * (i + 0.5) / nx) * math.cos(math.pi * (j + 0.5) / nr)
          for j in range(nr) for i in range(nx)]
    one, zero = [1.0] * len(sd), [0.0] * len(sd)
    names, cells = closure_cells(closure, one, zero, zero, [math.sqrt(3.0) * a for a in sd], 1.0,
                                 shear=sd if closure == 'AG' else None)
    work = WORK / ('thin-%s-%g' % (closure, deg))
    write_common(work, xn, rn, names, cells,
                 {'time-scheme': 'RK2', 'cfl': 0.8, 'dt-max': 1e3, 'time-accurate': True,
                  'space-reconstruction': 'MUSCL', 'flux-limiter': 'vanleer', 'nodes': nodes_lines(xn, rn, deg)},
                 {'time-threshold': THIN_T}, closure)
    rc_, log = run(work)
    if rc_ != 0:
        return rc_, None, None
    return 0, cells[3], read_solution(work / 'OUTPUT/field.tec')


def thin_leg(r, closure):
    """The seeded cloud on a 0.01-degree wedge against the same on a 1-degree wedge."""
    out = {}
    for deg in (0.01, 1.0):
        rc_, w0, sol = thin_run(closure, deg)
        if not r.check(rc_ == 0, 'thin %s %g deg: the run ends normally (exit %d)' % (closure, deg, rc_)):
            return
        out[deg] = sol
    scale = max(abs(a) for a in w0)
    get = lambda deg, nm: out[deg]['var'][out[deg]['names'].index(nm + '_p1')]
    wref = max(abs(a) for a in get(1.0, 'w'))
    r.check(wref >= 0.1 * scale, 'thin %s: the swirl is carried, max |w| %.3e -> %.3e at t = %g s (>= 0.1 of it)'
            % (closure, scale, wref, THIN_T))
    names = ['u', 'v', 'w'] + (['P13', 'P23'] if closure == 'AG' else [])
    d = max(abs(a - b) for nm in names for a, b in zip(get(0.01, nm), get(1.0, nm)))
    rate = math.log1p(d / max(wref, 1e-300)) / THIN_T
    mode = 2.0 * math.sqrt(3.0) / (0.01 * math.radians(0.01))
    r.check(d <= 1e-3 * scale, 'thin %s: 0.01 deg against 1 deg, max |%s| difference %.2e of the seed (<= 1e-3): '
            'growth or decay rate <= %.1e /s, the mirror mode was 2 a / dz = %.1e /s at r = 0.01 m'
            % (closure, ', '.join(names), d / scale, rate, mode))


def main():
    r = Report('Wedge swirl')
    res = {}
    for closure, theta in (('MK', 0.0), ('IG', 1e-4)):
        out = ring_leg(r, 'ring-%s-50' % closure, closure, 50, theta)
        if out is None:
            continue
        dM, dL, dr2, l1, peak = res[closure] = out
        r.check(abs(dM) <= 1e-12, 'ring %s nr 50: mass M/M0 - 1 = %+.3e (<= 1e-12)' % (closure, dM))
        r.check(abs(dL) <= 1e-2, 'ring %s nr 50: angular momentum L/L0 - 1 = %+.3e (<= 1e-2)' % (closure, dL))
        r.check(abs(dr2) <= 1e-2, 'ring %s nr 50: <r^2> / (s^2 <r0^2>) - 1 = %+.3e (<= 1e-2)' % (closure, dr2))
    mk = {}
    for nr in (25, 100):
        out = ring_leg(r, 'ring-MK-%d' % nr, 'MK', nr, 0.0)
        if out is not None:
            mk[nr] = out
            r.check(abs(out[0]) <= 1e-12, 'ring MK nr %d: mass M/M0 - 1 = %+.3e (<= 1e-12)' % (nr, out[0]))
    if 'MK' in res and len(mk) == 2:
        mk[50] = res['MK']
        for n, what, lo in ((3, 'L1(rho)', 1.3), (1, '|L/L0 - 1|', 0.9)):
            e = [abs(mk[nr][n]) for nr in (25, 50, 100)]
            o1, o2 = math.log2(e[0] / e[1]), math.log2(e[1] / e[2])
            r.check(min(o1, o2) >= lo, 'ring MK: %s %.3e, %.3e, %.3e at nr 25, 50, 100: orders %.2f, %.2f (>= %g)'
                    % (what, e[0], e[1], e[2], o1, o2, lo))
    ag_frozen_leg(r)
    out = ring_leg(r, 'dt-MK-50', 'MK', 50, 0.0, dtmax=1.0)
    if out is not None:
        dM, dL, dr2, l1, peak = out
        r.check(abs(dM) <= 1e-12, 'dt MK: mass M/M0 - 1 = %+.3e (<= 1e-12)' % dM)
        r.check(abs(dL) <= 1e-2, 'dt MK: L/L0 - 1 = %+.3e (<= 1e-2)' % dL)
        r.check(math.isfinite(peak) and peak < 2.0, 'dt MK: max rho %.4f, finite and below 2' % peak)
    thin_leg(r, 'IG')

    r.close(WORK)


if __name__ == '__main__':
    main()
