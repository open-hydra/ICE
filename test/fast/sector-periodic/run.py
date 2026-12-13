"""Fast test: a 3-D periodic sector (200 on both k faces of a block, setup_sectors).

The block is a sector of the full revolution about the x axis, its node plane k = nk the plane k = 0 turned: beyond
each end the other end, turned. Its ends are connections to each other, the flux of the seam computed once and handed
over turned; across k the states are reconstructed in each cell's cylindrical components. Pinned on, MK and IG
(P/rho 1e-4), no gas, no drag, faces other than the k faces 300 (AG is refused on a sector):

  ring      the ring in solid-body rotation of WedgeSwirl (Omega t = 1, nr 50) on sectors of 4 cells over 10 degrees
            and 8 cells over 45 degrees: the mass to 1e-12, and L/L0 - 1 and <r^2> within 1e-4 of the one-cell
            wedge's (a flow that does not vary about the axis has no slope across k, and every k face the same state
            on both sides: the sector is the wedge up to the cells' shape; measured within 3e-5)
  blob      a blob off the axis (r 0.05, width 0.01) turning with the cloud about x (Omega r = 1 m/s at r = 0.05),
            from -11.25 degrees across the +22.5-degree end of a sector of 16 cells over 45 degrees, nr 20, to t =
            0.0295 s: the mass to 1e-12, half of the blob carried over the seam to the other end, and the field
            within 1e-4 of its peak of the full annulus (128 cells over 360 degrees, eight blobs 45 degrees apart,
            itself a sector of 360 degrees), cell by cell (a rigid turn of the same sector moves it by 1e-5: the
            component-wise limiter in the frame of the mesh). The blob's tail reaches the outer wall (300 at r = 0.1),
            whose faces are turned off x, y and z: their mirror images keep its mass (with the two sides of a mirror
            face reconstructed independently, the wall let 1.5e-9 of it through)
  head-on   the blob of the sector leg in a block of the same shape whose k faces are 300, mirror walls at -/+ 22.5
            degrees, normals off the axes: the blob is driven into the +22.5-degree wall at 1 m/s and piles up there:
            the mass to 1e-12, and the last 4 cells before the wall hold more than 0.3 of it at the end (with the two
            sides of a mirror face reconstructed independently, MK lost 3.8e-2 of its mass here)
  threads   the MK blob at 3 threads: the field of 1 thread, bit for bit
  refusals  200 on the k faces of a 3-D slab (k planes translated, not turned), on face 5 only, and on half of
            face 5, and an AG family on a sector: the setup stops, saying why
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
NX, LX, R, R0AX = 2, 0.004, 0.1, 1e-8
OMEGA, RC, SIG, FLOOR = 10.0, 0.02, 0.005, 1e-10
RHOM, RP, T0 = 2000.0, 1e-5, 300.0
RB, SB, VB, PERIOD, TBLOB = 0.05, 0.01, 1.0, 45.0, 0.0295


def mesh(nr, nk, deg, slab=False):
    xn = [LX * i / NX for i in range(NX + 1)]
    rn = [R0AX + (R - R0AX) * j / nr for j in range(nr + 1)]
    th = [math.radians(deg) * (k / nk - 0.5) for k in range(nk + 1)]

    def node(i, j, k):
        if slab:
            return xn[i], rn[j], 0.01 * th[k]
        return xn[i], rn[j] * math.cos(th[k]), rn[j] * math.sin(th[k])
    nodes = [[node(i, j, k)[d] for k in range(nk + 1) for j in range(nr + 1) for i in range(NX + 1)] for d in range(3)]
    cen, vol = [], []
    for k in range(nk):
        for j in range(nr):
            for i in range(NX):
                p = [node(a, b, c) for c in (k, k + 1) for b in (j, j + 1) for a in (i, i + 1)]
                cen.append(tuple(sum(q[d] for q in p) / 8.0 for d in range(3)))
                vol.append(0.5 * (rn[j + 1] ** 2 - rn[j] ** 2) * (th[k + 1] - th[k]) * (xn[i + 1] - xn[i]))
    return nodes, cen, vol


def write_case(work, closure, nr, nk, deg, rho, vel, tend, slab=False, face5=200, face6=200, half5=False):
    nodes, cen, vol = mesh(nr, nk, deg, slab)
    if work.exists():
        shutil.rmtree(str(work))
    (work / 'INPUT').mkdir(parents=True)
    (work / 'OUTPUT').mkdir()
    n = len(rho)
    names = ['rho', 'u', 'v', 'w'] + {'IG': ['P'], 'AG': ['P11', 'P12', 'P13', 'P22', 'P23', 'P33']}.get(closure, []) \
        + ['T', 'n']
    cells = [rho, [a[0] for a in vel], [a[1] for a in vel], [a[2] for a in vel]]
    if closure == 'IG':
        cells.append([a * 1e-4 for a in rho])
    elif closure == 'AG':
        cells += [[a * 1e-4 * d for a in rho] for d in (1, 0, 0, 1, 0, 1)]
    cells += [[T0] * n, [a / (4.0 / 3.0 * math.pi * RP ** 3 * RHOM) for a in rho]]
    lines = [' VARIABLES ="x" "y" "z" ' + ' '.join('"%s"' % a for a in names),
             ' ZONE  T = B1, I=%d, J=%d, K=%d, DATAPACKING=BLOCK, VARLOCATION=([1-3]=NODAL,[4-%d]=CELLCENTERED)'
             % (NX + 1, nr + 1, nk + 1, 3 + len(names))]
    for d in nodes:
        lines += [' %.17E' % a for a in d]
    for c in cells:
        lines += [' %.17E' % a for a in c]
    (work / 'INPUT/ic.tec').write_text('\n'.join(lines) + '\n')
    rows = []
    rng = lambda m: range(1, m + 1)  # noqa: E731
    for f, ii, jj, kk in ((1, [1], rng(nr), rng(nk)), (2, [NX], rng(nr), rng(nk)), (3, rng(NX), [1], rng(nk)),
                          (4, rng(NX), [nr], rng(nk)), (5, rng(NX), rng(nr), [1]), (6, rng(NX), rng(nr), [nk])):
        for k in kk:
            for j in jj:
                for i in ii:
                    code = 300
                    if f == 5:
                        code = 300 if (half5 and j > nr // 2) else face5
                    elif f == 6:
                        code = face6
                    rows.append('%8d%8d%8d%8d%8d%8d' % (1, i, j, k, f, code))
    (work / 'INPUT/bc.txt').write_text('\n'.join(rows) + '\n')
    (work / 'INPUT/phase.txt').write_text('condensed-dispersed phase\nA 1\n')
    write_ini(work / 'input.ini', {
        'ICE-Parameters': {'time-threshold': tend},
        'ICE-Numerics': {'time-scheme': 'RK3', 'cfl': 0.5, 'time-accurate': True, 'space-reconstruction': 'MUSCL',
                         'flux-limiter': 'vanleer'},
        'ICE-Physics': {'drag': 'NoDrag', 'heat-transfer': 'NoHeat'},
        'ICE-Phase': {'density': RHOM, 'specific-heat': 1000.0},
        'ICE-Family1': {'closure': closure},
        'ICE-IO': {'ic-format': 'tecplot ascii', 'sol-format': 'tecplot ascii', 'shell-diter': 100000}})
    return cen, vol


def run(work, threads=1):
    if not ICE_BIN.exists():
        raise SystemExit('[fast] no ICE binary at %s -- build first' % ICE_BIN)
    with open(str(work / 'log'), 'w') as out:
        rc = subprocess.call([str(ICE_BIN)], cwd=str(work), stdout=out, stderr=subprocess.STDOUT,
                             env=dict(os.environ, OMP_NUM_THREADS=str(threads), KMP_STACKSIZE='100M'))
    return rc, (work / 'log').read_text(errors='replace')


def books(work, cen, vol):
    """(M, L, <r^2>, rho) of the IC and of the end."""
    out = []
    for path, sfx in (('INPUT/ic.tec', ''), ('OUTPUT/field.tec', '_p1')):
        s = read_solution(work / path)
        g = lambda nm: s['var'][s['names'].index(nm + sfx)]  # noqa: E731
        rho, v, w = g('rho'), g('v'), g('w')
        m = [a * b for a, b in zip(rho, vol)]
        M = sum(m)
        L = sum(mi * (c[1] * wi - c[2] * vi) for mi, c, vi, wi in zip(m, cen, v, w))
        r2 = sum(mi * (c[1] ** 2 + c[2] ** 2) for mi, c in zip(m, cen)) / M
        out.append((M, L, r2, rho))
    return out


def ring(r, closure, nr, nk, deg):
    work = WORK / ('ring-%s-%d-%g' % (closure, nk, deg))
    _, cen, _ = mesh(nr, nk, deg)
    rr = [math.hypot(c[1], c[2]) for c in cen]
    rho = [FLOOR + math.exp(-((x - RC) / SIG) ** 2) for x in rr]
    vel = [(0.0, -OMEGA * c[2], OMEGA * c[1]) for c in cen]
    cen, vol = write_case(work, closure, nr, nk, deg, rho, vel, 1.0 / OMEGA)
    rc, log = run(work)
    if not r.check(rc == 0, 'ring %s %d cells over %g deg: the run ends normally (exit %d)' % (closure, nk, deg, rc)):
        return None
    (M0, L0, q0, _), (M1, L1, q1, _) = books(work, cen, vol)
    return M1 / M0 - 1.0, L1 / L0 - 1.0, q1 / q0


def blob(closure, nk, deg, threads=1, tag='', **kw):
    work = WORK / ('blob-%s-%d-%g%s' % (closure, nk, deg, tag))
    _, cen, _ = mesh(20, nk, deg)
    rho = [FLOOR + sum(math.exp(-((c[1] - RB * math.cos(t)) ** 2 + (c[2] - RB * math.sin(t)) ** 2) / SB ** 2)
                       for t in [math.radians(-0.25 * PERIOD + m * PERIOD) for m in range(int(360 / PERIOD))])
           for c in cen]
    vel = [(0.0, -VB / RB * c[2], VB / RB * c[1]) for c in cen]
    cen, vol = write_case(work, closure, 20, nk, deg, rho, vel, TBLOB, **kw)
    rc, log = run(work, threads)
    return work, rc, cen, vol


def refusal(r, label, expect, closure='MK', **kw):
    work = WORK / ('refuse-' + label)
    _, cen, _ = mesh(10, 4, 10.0, kw.get('slab', False))
    write_case(work, closure, 10, 4, 10.0, [1.0] * len(cen), [(0.0, 0.0, 0.0)] * len(cen), 0.01, **kw)
    rc, log = run(work)
    r.check(rc != 0 and expect in log, 'refusal, %s: the setup stops (exit %d) saying "%s"' % (label, rc, expect))


def main():
    r = Report('Sector periodic')
    for closure in ('MK', 'IG'):
        wedge = ring(r, closure, 50, 1, 1.0)
        for nk, deg in ((4, 10.0), (8, 45.0)):
            out = ring(r, closure, 50, nk, deg)
            if out is None or wedge is None:
                continue
            r.check(abs(out[0]) <= 1e-12, 'ring %s %d x %g deg: mass M/M0 - 1 = %+.3e (<= 1e-12)' % (closure, nk, deg,
                                                                                                    out[0]))
            r.check(abs(out[1] - wedge[1]) <= 1e-4 and abs(out[2] / wedge[2] - 1.0) <= 1e-4,
                    'ring %s %d x %g deg: L/L0 - 1 %+.4e, <r^2> ratio %.6f; the wedge %+.4e, %.6f (within 1e-4)'
                    % (closure, nk, deg, out[1], out[2], wedge[1], wedge[2]))
        ws, rcs, cens, vols = blob(closure, 16, 45.0)
        wa, rca, cena, vola = blob(closure, 128, 360.0)
        if not (r.check(rcs == 0, 'blob %s on the sector: the run ends normally (exit %d)' % (closure, rcs)) and
                r.check(rca == 0, 'blob %s on the annulus: the run ends normally (exit %d)' % (closure, rca))):
            continue
        (M0, _, _, rho0), (M1, _, _, rho1) = books(ws, cens, vols)
        r.check(abs(M1 / M0 - 1.0) <= 1e-12, 'blob %s: sector mass M/M0 - 1 = %+.3e (<= 1e-12)' % (closure,
                                                                                                M1 / M0 - 1.0))
        last = lambda rho: sum(a * b for n, (a, b) in enumerate(zip(rho, vols)) if n // (NX * 20) >= 12)  # noqa
        r.check(last(rho0) < 0.1 * M0 and last(rho1) > 0.3 * M1,
                'blob %s: the last 4 cells before the seam hold %.3f of the mass at the start, %.3f at the end '
                '(the blob reaches the seam; > 0.3)' % (closure, last(rho0) / M0, last(rho1) / M1))
        first = lambda rho: sum(a * b for n, (a, b) in enumerate(zip(rho, vols)) if n // (NX * 20) < 4)  # noqa
        r.check(first(rho1) > 0.2 * M1, 'blob %s: the first 4 cells after the seam hold %.3f of the mass at the end '
                '(carried over the seam; > 0.2)' % (closure, first(rho1) / M1))
        sa = read_solution(wa / 'OUTPUT/field.tec')
        ra = sa['var'][sa['names'].index('rho_p1')]
        d = max(abs(rho1[i + NX * (j + 20 * k)] - ra[i + NX * (j + 20 * (k + 56))])
                for k in range(16) for j in range(20) for i in range(NX))
        r.check(d <= 1e-4 * max(rho1), 'blob %s: sector against the full annulus, max |rho difference| %.2e of the '
                'peak (<= 1e-4)' % (closure, d / max(rho1)))
        wh, rch, cenh, volh = blob(closure, 16, 45.0, tag='-wall', face5=300, face6=300)
        if r.check(rch == 0, 'head-on %s: the run ends normally (exit %d)' % (closure, rch)):
            (H0, _, _, _), (H1, _, _, rhoh) = books(wh, cenh, volh)
            r.check(abs(H1 / H0 - 1.0) <= 1e-12, 'head-on %s: mass M/M0 - 1 = %+.3e (<= 1e-12), the k faces 300 walls '
                    'turned -/+ 22.5 deg' % (closure, H1 / H0 - 1.0))
            r.check(last(rhoh) > 0.3 * H1, 'head-on %s: the last 4 cells before the wall hold %.3f of the mass at the '
                    'end (the blob reaches the wall; > 0.3)' % (closure, last(rhoh) / H1))
        if closure == 'MK':
            w3, rc3, _, _ = blob(closure, 16, 45.0, threads=3, tag='-3')
            same = rc3 == 0 and (w3 / 'OUTPUT/field.tec').read_bytes() == (ws / 'OUTPUT/field.tec').read_bytes()
            r.check(same, 'threads: the MK blob at 3 threads writes the field of 1 thread, bit for bit')
    refusal(r, 'a 3-D slab', 'is not its plane k = 0 turned about the x axis', slab=True)
    refusal(r, '200 on face 5 only', 'both its k faces must carry 200 on every cell', face6=300)
    refusal(r, '200 on half of face 5', 'both its k faces must carry 200 on every cell', half5=True)
    refusal(r, 'AG on a sector', 'is AG: AG is refused on a sector', closure='AG')
    r.close(WORK)


if __name__ == '__main__':
    main()
