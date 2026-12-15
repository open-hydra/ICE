#!/usr/bin/env python3
"""R: a cloud on a cut-overlap pair at first order (codes 105, 106; ICE_IO_Cut, the cut branches of the scheme).

The pairs are those of common.cut_pair, as ATLAS's BCB writes them for two axis-aligned blocks: G = [-0.25, 1] x
[0, 1]^2 of cells 1/(12 r), H = [0.27, 0.27 + 8/15] x [0.29, 0.69] x [0.31, 0.71] of cells 0.8 of G's, every face of
H a 105 face, G's faces 400 (201 in R2, R3's 4b, R6 (b) and R7); the wedge pair is the same in (x, r - 1), one cell of
one degree in k.
Masses and momenta are composite: H's cells and G's cells but the retired ones, each with its volume in ICE (the open
one of a cut cell: the two members of a group hold one state, so the group counts once with its volume).

  R1 free stream (r = 1, and the wedge pair), MK, IG and AG: a uniform cloud, rho = 1, u = (1, 0.5, 0.25) (on the
     wedge (1, 0, 0), the uniform flow a wedge carries), IG's P = 0.25, AG's P11 = 1, P22 = P33 = 0.25 (the side
     faces of the wedge, 200, and the cut cells' open parts of them carry its pressure), 20 steps: |rho - 1|,
     |u - u0| and |P - P0| over G's cells but the retired ones and H's cells at most 6e-10 x t_end (P relative to
     P11's)
  R2 conservation (r = 2), MK, IG and AG (P proportional to rho as in R1): cloud 4a, rho = (1 - r^2/R^2)^2, R =
     0.14, centred at (0.3, 0.4, 0.5), u = (1, 0.5, 0.25), until t = 0.5, forward Euler, G periodic (its outer faces
     201: the pair is closed): the composite mass and momentum at every solution (every 10 steps) within 9e-14 of
     their start, relative to the cloud's; the two members of every group alike, bit for bit; non-vacuity: H's mass
     changes by at least 0.25 of the cloud's (every face of H is a 105 face, so that change crossed the pieces), else
     FAIL "no flux crossed the cut"; and stage by stage, MK: the first 12 steps with a solution after each (forward
     Euler, one stage a step), the composite mass within 1e-13 of the stage before's at each stage, H's mass changed
     at each by more than 1e-6 of the cloud's (the cloud straddles H's faces from the start). The whole run's stages
     one by one would write 70 solutions of 5 MB: its drift is checked every 10 steps
  R3 positivity (r = 2), MK and IG (P = 0.25 rho, as R1): 4a, and 4b (two clouds of R = 0.12 at (0.02, 0.45, 0.5),
     u = (1, 0, 0), and (0.52, 0.45, 0.5), u = (-1, 0, 0), until t = 0.4, the pair's G periodic as R2): no density
     floored (no floor warning in the log), on the pair and on G alone (the control, its outer faces 400); 4b's
     composite mass on the pair at the end within 9e-14 of its start. With G's faces 400 the pair would lose mass
     through them (8.4e-8 of it by t = 0.4, MK): the tails of the cloud moving +x cross the cut where H's finer cells
     hold a thinner tail of the other one, pass through H and leave through G's face x = 1
  R4 a steady run (r = 1): an inlet (402, 1 kg/m3 at 1 m/s along x, drops of the cloud's size and temperature) on
     G's face 1, the cloud at 0.5 kg/m3 and 1 m/s, local steps, res-threshold 1e-10: the run stops on the residual
     before iter-threshold; the uniform inflow, the exact steady state of the first-order scheme with the cut cells and
     groups, in every cell but the retired ones (|rho - 1| and |u - (1, 0, 0)| at most 1e-9); the members of every
     group alike, bit for bit
  R5 drag relaxation (r = 1), one-way coupled (gas.tec, both blocks): verification A's cloud at rest in A's uniform
     gas at 10 m/s, Stokes drag, RK2, dt-max tau/500, to t = tau: every cell but the retired ones at u_g (1 -
     exp(-t/tau)) to 1e-5 of u_g, v and w 0, all of them alike to 1e-12 of u_g, the members of every group alike; the
     same case at 2 threads in 2 thread groups (ICE_THREAD_GROUPS, the grouped sources), its banner saying so, its
     solution bit for bit the one-group run's
  R6 two MK families, one copy of the BC file for both (so ngroups = 2 through the 105 path: the 105 record of family
     p of boundary cell n is BC entry (n - 1) x 2 + p): (a) free stream (r = 1), family 1 rho = 1, u = (1, 0.5, 0.25),
     family 2 rho = 0.5, u = (-0.75, 0.3, -0.5), each kept as R1; (b) conservation (r = 2, G periodic as R2), family 1
     cloud 4a, family 2 a cloud of twice 4a's peak at (0.7, 0.5, 0.45) moving (-1, -0.25, 0): each family's composite
     mass and momentum as R2, and each crosses the cut (H's mass changed by 0.25 of its cloud); (c) (r = 1) family 1 a
     4a cloud on 1 kg/m3 at (0.3, 0.4, 0.5) moving (1, 0.5, 0.25), family 2 twice a 4a cloud on 0.5 kg/m3 at (0.7,
     0.5, 0.4) moving (-0.75, 0.3, -0.5), dt-max 2e-3 (it binds: the step is not the families'), 30 steps: each family
     in company bit for bit itself alone; non-vacuity: each family's density in H moved by more than 1e-3
  R7 the floor's line on a cut-overlap mesh (r = 1, G periodic as R2): 4a, cfl 1.5, far above the stable step, 10
     steps of forward Euler and of RK2, shell-diter 5: densities floored, and the line "cut-overlap mesh, so far: most
     negative density before the floor X kg/m3 (family p, block b, cell i j k), mass the floor added Y kg" at the shell
     cadence and its "over the run" twin once at the end, X below 0, Y above 1e-12 of the cloud's mass; the composite
     mass's change less Y within 9e-14 of the cloud's mass (the floor's mass enters the later stages of a step as
     their state does, so with RK2 too)

ICE_BIN selects the binary; ICE_KEEP_WORK keeps work/ after a pass; ICE_R_LEGS (default "r1 r2 r3 r4 r5 r6 r7")
the legs."""
import math
import os
import re
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import (Report, cut_pair, cut_pair_cells, cut_pair_nodes, write_cut_case, write_tec_nodes,  # noqa: E402
                    inlet_payload, run_ice, read_solution, try_run, CUT_P_IG, CUT_P_AG)

WORK = HERE / 'work'
COMMENT = 'ICE test/verification/R-cut-overlap/run.py'


def run(d):
    """run_ice in d: True, or the exception try_run records as a FAIL"""
    run_ice(d)
    return True


def volumes(pair, b):
    """the volume ICE gives each cell of block b, in Tecplot's order: the open volume of a cut cell, 0 for a retired
    one, the whole volume (in closed form) elsewhere"""
    out = []
    for c, _, v in cut_pair_cells(pair, b):
        if b == 'G' and c in pair['cells']:
            cl, _, vo, _ = pair['cells'][c]
            v = vo if cl == 1 else (0.0 if cl == 2 else v)
        out.append(v)
    return out


def totals(pair, fields):
    """composite mass and momentum, and H's mass, of {block: [rho, u, v, w] per cell}"""
    m, p, mh = 0.0, [0.0, 0.0, 0.0], 0.0
    for b in fields:
        rho, u, v, w = fields[b][:4]
        for q, vol in enumerate(volumes(pair, b)):
            m += rho[q] * vol
            for a, comp in enumerate((u, v, w)):
                p[a] += rho[q] * comp[q] * vol
            if b == 'H':
                mh += rho[q] * vol
    return m, p, mh


# The variables of a family of each closure in a solution, in order (cut_class comes last, after them)
NVAR = {'MK': 6, 'IG': 7, 'AG': 12}


def groups_apart(pair, sol, nv=6):
    """the groups whose two members hold different values of some variable of the family (its first nv) in G's
    solution sol (not cut_class, the last variable, which is each cell's own class)"""
    n = [a.n for a in pair['G']]
    at = lambda c: (c[0] - 1) + n[0] * ((c[1] - 1) + n[1] * (c[2] - 1))      # noqa: E731
    return sum(1 for c, h in pair['hold'].items()
               if c != h and any(var[at(c)] != var[at(h)] for var in sol['G'][:nv]))


def solution(d, name, blocks=('G', 'H')):
    """{block: variables} of OUTPUT/<name>, and its time"""
    out, t = {}, None
    for z, b in enumerate(blocks):
        s = read_solution(d / 'OUTPUT' / name, zone=z)
        out[b] = s['var']
        t = s['time']
    return out, t


# The pressures of a closure's uniform cloud of density 1, by their index in the solution
P0 = {'MK': {}, 'IG': {4: CUT_P_IG},
      'AG': {4: CUT_P_AG[0], 5: 0.0, 6: 0.0, 7: CUT_P_AG[1], 8: 0.0, 9: CUT_P_AG[2]}}


def r1(rep):
    for closure in ('MK', 'IG', 'AG'):
        for label, wedge, u0 in (('r = 1', 0.0, (1.0, 0.5, 0.25)), ('wedge', 1.0, (1.0, 0.0, 0.0))):
            pair = cut_pair('box', 1, False, wedge)
            d = WORK / ('r1-' + label.replace(' ', '').replace('=', '') + ('' if closure == 'MK' else '-' + closure))
            write_cut_case(d, pair, lambda x: (1.0,) + u0, 20, 1e30, comment=COMMENT, closure=closure)
            if try_run(rep, run, d) is None:
                continue
            sol, t = solution(d, 'field.tec')
            worst_r, worst_u, worst_p = 0.0, 0.0, 0.0
            scale = max(P0[closure].values()) if P0[closure] else 1.0
            for b in ('G', 'H'):
                vol = volumes(pair, b)
                for q in range(len(vol)):
                    if vol[q] == 0.0:
                        continue
                    worst_r = max(worst_r, abs(sol[b][0][q] - 1.0))
                    worst_u = max(worst_u, max(abs(sol[b][1 + a][q] - u0[a]) for a in range(3)))
                    for v, p0 in P0[closure].items():
                        worst_p = max(worst_p, abs(sol[b][v][q] - p0) / scale)
            bound = 6e-10 * abs(t)
            rep.check(worst_r <= bound and worst_u <= bound and worst_p <= bound,
                      'R1 %s %s: free stream kept over 20 steps to t = %.3e: |rho - 1| %.2e, |u - u0| %.2e%s (bound '
                      '%.2e)' % (closure, label, abs(t), worst_r, worst_u,
                                 ', |P - P0| %.2e' % worst_p if P0[closure] else '', bound))


def cloud_4a(x):
    r2 = (x[0] - 0.3) ** 2 + (x[1] - 0.4) ** 2 + (x[2] - 0.5) ** 2
    rho = (1.0 - r2 / 0.14 ** 2) ** 2 if r2 < 0.14 ** 2 else 0.0
    return rho, 1.0, 0.5, 0.25


def cloud_4b(x):
    for c, u in ((0.02, 1.0), (0.52, -1.0)):
        r2 = (x[0] - c) ** 2 + (x[1] - 0.45) ** 2 + (x[2] - 0.5) ** 2
        if r2 < 0.12 ** 2:
            return (1.0 - r2 / 0.12 ** 2) ** 2, u, 0.0, 0.0
    return 0.0, 0.0, 0.0, 0.0


def r2(rep):
    for closure in ('MK', 'IG', 'AG'):
        r2_closure(rep, closure)
    r2_stages(rep)


def r2_stages(rep):
    pair = cut_pair('box', 2)
    pair['codes'][1] = {f: (201 if c == 400 else c) for f, c in pair['codes'][1].items()}
    d = WORK / 'r2-4a-stages'
    nstep = 12
    ic = write_cut_case(d, pair, cloud_4a, nstep, 0.5, scheme='euler', cfl=0.4, sol_diter=1, comment=COMMENT)
    if try_run(rep, run, d) is None:
        return
    m0, _, mh0 = totals(pair, {b: ic[b] for b in ic})
    files = sorted((d / 'OUTPUT').glob('field[0-9]*.tec'), key=lambda f: int(f.stem[len('field'):]))
    worst, least, apart, prev, prevh = 0.0, float('inf'), 0, m0, mh0
    for f in files:
        sol, _ = solution(d, f.name)
        m, _, mh = totals(pair, sol)
        worst = max(worst, abs(m - prev) / m0)
        least = min(least, abs(mh - prevh) / m0)
        apart = max(apart, groups_apart(pair, sol))
        prev, prevh = m, mh
    rep.check(len(files) == nstep and worst <= 1e-13 and least > 1e-6 and apart == 0,
              'R2 4a, stage by stage (%d solutions of %d stages, forward Euler): the composite mass within %.2e of the '
              'stage before\'s at most (bound 1e-13), H\'s mass changed by %.2e of the cloud\'s at least (more than '
              '1e-6), %d groups apart' % (len(files), nstep, worst, least, apart))


def r2_closure(rep, closure):
    pair = cut_pair('box', 2)
    # G periodic: what leaves through one of its outer faces enters through the opposite one. Through a 400 face the
    # tails of a first-order cloud would leave long before the cloud itself reached it: the explicit stencil spreads it
    # by a cell per step
    pair['codes'][1] = {f: (201 if c == 400 else c) for f, c in pair['codes'][1].items()}
    d = WORK / ('r2-4a' + ('' if closure == 'MK' else '-' + closure))
    ic = write_cut_case(d, pair, cloud_4a, 10 ** 6, 0.5, scheme='euler', cfl=0.4, sol_diter=10, comment=COMMENT,
                        closure=closure)
    if try_run(rep, run, d) is None:
        return
    tag = '4a' if closure == 'MK' else '4a %s' % closure
    m0, p0, mh0 = totals(pair, {b: ic[b] for b in ic})
    files = sorted((d / 'OUTPUT').glob('field[0-9]*.tec'), key=lambda f: int(f.stem[len('field'):]))
    files.append(d / 'OUTPUT' / 'field.tec')
    drift_m, drift_p, mh, apart = 0.0, 0.0, mh0, 0
    for f in files:
        sol, t = solution(d, f.name)
        m, p, mh = totals(pair, sol)
        drift_m = max(drift_m, abs(m - m0) / m0)
        drift_p = max(drift_p, max(abs(p[a] - p0[a]) for a in range(3)) / m0)
        apart = max(apart, groups_apart(pair, sol, NVAR[closure]))
    rep.check(drift_m <= 9e-14, 'R2 %s: the composite mass at %d solutions to t = %.3f within %.2e of its start '
              '(bound 9e-14)' % (tag, len(files), abs(t), drift_m))
    rep.check(drift_p <= 9e-14, 'R2 %s: the composite momentum within %.2e of the cloud\'s mass x 1 m/s (bound '
              '9e-14)' % (tag, drift_p))
    rep.check(apart == 0, 'R2 %s: the two members of each of the %d groups hold one state at every solution (%d '
              'apart)' % (tag, pair['ngroups'], apart))
    moved = abs(mh - mh0) / m0
    rep.check(moved >= 0.25, 'R2 %s: H\'s mass changed by %.3f of the cloud\'s (at least 0.25)%s'
              % (tag, moved, '' if moved >= 0.25 else ': no flux crossed the cut'))


def r3(rep):
    for closure in ('MK', 'IG'):
        for label, cloud, t_end in (('4a', cloud_4a, 0.5), ('4b', cloud_4b, 0.4)):
            pair = cut_pair('box', 2)
            if label == '4b':
                # G periodic (R2): through a 400 face the tails of the cloud moving +x, past the other one where H's
                # finer cells hold a thinner tail of it, would leave the pair, a mass ICE conserves
                pair['codes'][1] = {f: (201 if c == 400 else c) for f, c in pair['codes'][1].items()}
            for one in (False, True):
                d = WORK / ('r3-%s-%s%s' % (label, 'one' if one else 'pair', '' if closure == 'MK' else '-' + closure))
                ic = write_cut_case(d, pair, cloud, 10 ** 6, t_end, scheme='RK2', cfl=0.4, one_block=one,
                                    comment=COMMENT, closure=closure)
                if try_run(rep, run, d) is None:
                    continue
                log = (d / 'log').read_text(errors='replace')
                floored = 'negative densit' in log
                rep.check(not floored, 'R3 %s %s, %s: no density floored'
                          % (closure, label, 'G alone' if one else 'the pair'))
                if label != '4b' or one:
                    continue
                sol, t = solution(d, 'field.tec')
                m0 = totals(pair, ic)[0]
                drift = abs(totals(pair, sol)[0] - m0) / m0
                rep.check(drift <= 9e-14, 'R3 %s 4b, the pair: the composite mass at t = %.3f within %.2e of its start '
                          '(bound 9e-14)' % (closure, abs(t), drift))


def history_last(d):
    """the last row of OUTPUT/residual-history.dat: (iteration, the row's numbers), or None"""
    path = d / 'OUTPUT' / 'residual-history.dat'
    last = None
    if path.exists():
        for line in path.read_text().split('\n'):
            f = line.split()
            if f and f[0].isdigit():
                last = (int(f[0]), f[1:])
    return last


def r4(rep):
    pair = cut_pair('box', 1)
    d = WORK / 'r4-steady'
    iters = 20000
    write_cut_case(d, pair, lambda x: (0.5, 1.0, 0.0, 0.0), iters, 1e30, comment=COMMENT,
                   ini={'ICE-Parameters': {'res-threshold': 1e-10},
                        'ICE-Numerics': {'time-accurate': False},
                        'ICE-IO': {'res-diter': 1}})
    # G's face 1 an inlet: 1 kg/m3 at 1 m/s, drops of the cloud's mass (1e-9 kg: 1e9 per kg/m3 at 2000 kg/m3) at 300 K
    radius = (3.0 * 1e-9 / (4.0 * math.pi * 2000.0)) ** (1.0 / 3.0)
    path = d / 'INPUT' / 'bc.txt'
    out = []
    for line in path.read_text().split('\n'):
        f = line.split()
        if len(f) == 6 and f[0] == '1' and f[4] == '1' and f[5] == '400':
            out.append(line[:-3] + '402')
            out.append('   ' + inlet_payload(1.0, 1.0, 300.0, radius))
        else:
            out.append(line)
    path.write_text('\n'.join(out))
    if try_run(rep, run, d) is None:
        return
    last = history_last(d)
    rep.check(last is not None and last[0] < iters, 'R4 steady: stopped on res-threshold 1e-10 at iteration %s (of '
              '%d)' % (last[0] if last else 'none', iters))
    sol, _ = solution(d, 'field.tec')
    worst_r, worst_u = 0.0, 0.0
    for b in ('G', 'H'):
        vol = volumes(pair, b)
        for q in range(len(vol)):
            if vol[q] == 0.0:
                continue
            worst_r = max(worst_r, abs(sol[b][0][q] - 1.0))
            worst_u = max(worst_u, max(abs(sol[b][1 + a][q] - (1.0, 0.0, 0.0)[a]) for a in range(3)))
    rep.check(worst_r <= 1e-9 and worst_u <= 1e-9, 'R4 steady: the uniform inflow in every cell but the retired '
              'ones: |rho - 1| %.2e, |u - (1, 0, 0)| %.2e (bound 1e-9)' % (worst_r, worst_u))
    apart = groups_apart(pair, sol)
    rep.check(apart == 0, 'R4 steady: the two members of each of the %d groups alike (%d apart)'
              % (pair['ngroups'], apart))


# Verification A's gas and cloud (common.Physics): the gas at 10 m/s, the drops of 1e-9 kg at 1000 kg/m3
GAS = {'rho': 1.2, 'u': 10.0, 'T': 300.0, 'R': 287.05, 'gam': 1.4, 'k': 0.026, 'mu': 1.8e-5}
RHO_AL = 1000.0


def drag_case(d, pair, t_end, dt_max):
    write_cut_case(d, pair, lambda x: (1.0, 0.0, 0.0, 0.0), 10 ** 6, t_end, comment=COMMENT,
                   ini={'ICE-Numerics': {'dt-max': dt_max},
                        'ICE-Physics': {'drag': 'Stokes', 'heat-transfer': 'Stokes'},
                        'ICE-Phase': {'density': RHO_AL, 'specific-heat': 900}})
    blocks = []
    for b in ('G', 'H'):
        ax = pair[b]
        nc = ax[0].n * ax[1].n * ax[2].n
        rows = [[GAS['rho']] * nc, [GAS['u']] * nc, [0.0] * nc, [0.0] * nc, [GAS['T']] * nc, [GAS['R']] * nc,
                [GAS['gam']] * nc, [GAS['k']] * nc, [GAS['mu']] * nc, [0.0] * nc]
        blocks.append(((ax[0].n + 1, ax[1].n + 1, ax[2].n + 1), cut_pair_nodes(pair, b), rows,
                       'B%d-GAS' % (len(blocks) + 1)))
    write_tec_nodes(d / 'INPUT' / 'gas.tec', ['rho', 'u', 'v', 'w', 'T', 'R', 'gam', 'k', 'mu', 'dt'], blocks)


def r5(rep):
    pair = cut_pair('box', 1)
    # tau of the drops ICE reads: 1e9 drops per kg/m3 of the cloud (write_cut_case), of 1e-9 kg at RHO_AL
    r = (3.0 * 1e-9 / (4.0 * math.pi * RHO_AL)) ** (1.0 / 3.0)
    tau = RHO_AL * (2.0 * r) ** 2 / (18.0 * GAS['mu'])
    sols = {}
    for label, threads, groups in (('one', 1, '1'), ('groups', 2, '2')):
        d = WORK / ('r5-drag-' + label)
        drag_case(d, pair, tau, tau / 500.0)
        os.environ['ICE_THREAD_GROUPS'] = groups
        try:
            ok = try_run(rep, run_ice_threads, d, threads)
        finally:
            del os.environ['ICE_THREAD_GROUPS']
        if ok is None:
            return
        sols[label] = d
    sol, t = solution(sols['one'], 'field.tec')
    ref = GAS['u'] * (1.0 - math.exp(-t / tau))
    worst, lo, hi, side = 0.0, float('inf'), -float('inf'), 0.0
    for b in ('G', 'H'):
        vol = volumes(pair, b)
        for q in range(len(vol)):
            if vol[q] == 0.0:
                continue
            u = sol[b][1][q]
            worst = max(worst, abs(u - ref) / GAS['u'])
            lo, hi = min(lo, u), max(hi, u)
            side = max(side, abs(sol[b][2][q]), abs(sol[b][3][q]))
    rep.check(worst <= 1e-5 and side == 0.0, 'R5 drag: every cell but the retired ones at u_g (1 - exp(-t/tau)) at t '
              '= %.4f tau to %.2e of u_g (bound 1e-5), v and w %.1e' % (t / tau, worst, side))
    rep.check(hi - lo <= 1e-12 * GAS['u'], 'R5 drag: all of them alike to %.1e of u_g (bound 1e-12)'
              % ((hi - lo) / GAS['u']))
    apart = groups_apart(pair, sol)
    rep.check(apart == 0, 'R5 drag: the two members of each of the %d groups alike (%d apart)'
              % (pair['ngroups'], apart))
    log = (sols['groups'] / 'log').read_text(errors='replace')
    m = re.search(r'thread groups (\d+) \(asked', log)
    same = ((sols['one'] / 'OUTPUT' / 'field.tec').read_bytes() ==
            (sols['groups'] / 'OUTPUT' / 'field.tec').read_bytes())
    rep.check(m is not None and m.group(1) == '2' and same, 'R5 drag, 2 threads in 2 thread groups (banner: %s): '
              'the solution %s' % ('thread groups ' + m.group(1) if m else 'no thread groups',
                                   'bit for bit the one-group run\'s' if same else 'DIFFERS from the one-group run\'s'))


def r6_cloud(c, rho0, amp, u):
    """state(x): rho0 plus amp times a 4a cloud (R = 0.14) centred at c, moving at u"""
    def state(x):
        r2 = sum((x[a] - c[a]) ** 2 for a in range(3))
        bump = (1.0 - r2 / 0.14 ** 2) ** 2 if r2 < 0.14 ** 2 else 0.0
        return (rho0 + amp * bump,) + u
    return state


R6_FAMILIES = (r6_cloud((0.3, 0.4, 0.5), 1.0, 1.0, (1.0, 0.5, 0.25)),
               r6_cloud((0.7, 0.5, 0.4), 0.5, 2.0, (-0.75, 0.3, -0.5)))


R6_FREE = ((1.0, (1.0, 0.5, 0.25)), (0.5, (-0.75, 0.3, -0.5)))


def cloud_6b(x):
    r2 = (x[0] - 0.7) ** 2 + (x[1] - 0.5) ** 2 + (x[2] - 0.45) ** 2
    rho = 2.0 * (1.0 - r2 / 0.14 ** 2) ** 2 if r2 < 0.14 ** 2 else 0.0
    return rho, -1.0, -0.25, 0.0


def r6(rep):
    r6_free(rep)
    r6_conservation(rep)
    r6_alone(rep)


def r6_free(rep):
    pair = cut_pair('box', 1)
    d = WORK / 'r6-free'
    write_cut_case(d, pair, None, 20, 1e30, comment=COMMENT,
                   families=[(lambda r, u: (lambda x: (r,) + u))(r, u) for r, u in R6_FREE])
    if try_run(rep, run, d) is None:
        return
    sol, t = solution(d, 'field.tec')
    for p, (r0, u0) in enumerate(R6_FREE, start=1):
        worst_r, worst_u = 0.0, 0.0
        for b in ('G', 'H'):
            vol = volumes(pair, b)
            for q in range(len(vol)):
                if vol[q] == 0.0:
                    continue
                worst_r = max(worst_r, abs(sol[b][6 * (p - 1)][q] - r0) / r0)
                worst_u = max(worst_u, max(abs(sol[b][6 * (p - 1) + 1 + a][q] - u0[a]) for a in range(3)))
        bound = 6e-10 * abs(t)
        rep.check(worst_r <= bound and worst_u <= bound, 'R6 two MK families, family %d: free stream kept over 20 '
                  'steps to t = %.3e: |rho/rho0 - 1| %.2e, |u - u0| %.2e (bound %.2e)' % (p, abs(t), worst_r, worst_u,
                                                                                         bound))


def r6_conservation(rep):
    pair = cut_pair('box', 2)
    pair['codes'][1] = {f: (201 if c == 400 else c) for f, c in pair['codes'][1].items()}
    d = WORK / 'r6-conservation'
    ic = write_cut_case(d, pair, None, 10 ** 6, 0.5, scheme='euler', cfl=0.4, sol_diter=10, comment=COMMENT,
                        families=[cloud_4a, cloud_6b])
    if try_run(rep, run, d) is None:
        return
    files = sorted((d / 'OUTPUT').glob('field[0-9]*.tec'), key=lambda f: int(f.stem[len('field'):]))
    files.append(d / 'OUTPUT' / 'field.tec')
    sols = [solution(d, f.name) for f in files]
    for p in (1, 2):
        pick = lambda fields: {b: fields[b][6 * (p - 1):6 * (p - 1) + 4] for b in fields}      # noqa: E731
        m0, p0, mh0 = totals(pair, pick(ic))
        drift_m, drift_p, mh = 0.0, 0.0, mh0
        for sol, t in sols:
            m, mom, mh = totals(pair, pick(sol))
            drift_m = max(drift_m, abs(m - m0) / m0)
            drift_p = max(drift_p, max(abs(mom[a] - p0[a]) for a in range(3)) / m0)
        moved = abs(mh - mh0) / m0
        rep.check(drift_m <= 9e-14 and drift_p <= 9e-14 and moved >= 0.25,
                  'R6 two MK families, family %d: the composite mass and momentum at %d solutions to t = %.3f within '
                  '%.2e and %.2e of their start (bound 9e-14), H\'s mass changed by %.3f of the cloud\'s (at least '
                  '0.25)' % (p, len(sols), abs(sols[-1][1]), drift_m, drift_p, moved))


def r6_alone(rep):
    pair = cut_pair('box', 1)
    ini = {'ICE-Numerics': {'dt-max': 2e-3}}
    cases = [WORK / 'r6-both'] + [WORK / ('r6-alone%d' % p) for p in (1, 2)]
    ic = write_cut_case(cases[0], pair, None, 30, 1e30, comment=COMMENT, ini=ini, families=list(R6_FAMILIES))
    for p, st in enumerate(R6_FAMILIES, start=1):
        write_cut_case(cases[p], pair, st, 30, 1e30, comment=COMMENT, ini=ini)
    for d in cases:
        if try_run(rep, run, d) is None:
            return
    sol, t = solution(cases[0], 'field.tec')
    for p in (1, 2):
        alone, ta = solution(cases[p], 'field.tec')
        ndiff, ncell = 0, 0
        for b in ('G', 'H'):
            for v in range(6):
                ndiff += sum(1 for x, y in zip(sol[b][6 * (p - 1) + v], alone[b][v]) if x != y)
            ncell += len(alone[b][0])
        moved = max(abs(x - y) for x, y in zip(sol['H'][6 * (p - 1)], ic['H'][6 * (p - 1)]))
        rep.check(ta == t and ndiff == 0 and moved > 1e-3, 'R6 two MK families, family %d in company: bit for bit '
                  'itself alone over the %d cells of G and H at t = %.3e (%d values differ), its density in H moved by '
                  '%.2e (non-vacuity > 1e-3)' % (p, ncell, abs(t), ndiff, moved))


def floor_lines(d):
    """the floor's lines in the log of the run in d: the count of densities floored over the run (0 without its line),
    and the cut-overlap mesh's lines {'so far': [(X, Y)], 'over the run': [(X, Y)]}"""
    log = (d / 'log').read_text(errors='replace')
    m = re.search(r'negative densities floored after an update over the run: (\d+)', log)
    out = {'so far': [], 'over the run': []}
    for c in re.finditer(r'cut-overlap mesh, (so far|over the run): most negative density before the floor\s+(\S+) '
                         r'kg/m3 \(family \d+, block \d+, cell [ 0-9]+\), mass the floor added\s+(\S+) kg', log):
        out[c.group(1)].append((float(c.group(2)), float(c.group(3))))
    return int(m.group(1)) if m else 0, out


def r7(rep):
    pair = cut_pair('box', 1)
    pair['codes'][1] = {f: (201 if c == 400 else c) for f, c in pair['codes'][1].items()}
    for scheme in ('euler', 'RK2'):
        d = WORK / ('r7-floor-' + scheme)
        ic = write_cut_case(d, pair, cloud_4a, 10, 1e30, scheme=scheme, cfl=1.5, comment=COMMENT,
                            ini={'ICE-IO': {'shell-diter': 5}})
        if try_run(rep, run, d) is None:
            continue
        sol, _ = solution(d, 'field.tec')
        m0, m1 = totals(pair, ic)[0], totals(pair, sol)[0]
        n, lines = floor_lines(d)
        x, y = lines['over the run'][0] if len(lines['over the run']) == 1 else (None, None)
        off = abs(m1 - m0 - (y or 0.0)) / m0
        rep.check(n > 0 and len(lines['so far']) > 0 and x is not None and x < 0.0 and y > 1e-12 * m0 and off <= 9e-14,
                  'R7 %s, cfl 1.5, 10 steps: %d densities floored; the cut-overlap line %d time(s) so far, %d time(s) '
                  'over the run: the most negative density before the floor %s kg/m3, the floor added %s kg (%s of the '
                  'cloud\'s mass, above 1e-12); the composite mass %.15e -> %.15e, its change less the floor\'s %.2e of '
                  'it (bound 9e-14)' % (scheme, n, len(lines['so far']), len(lines['over the run']), x, y,
                                        '%.2e' % (y / m0) if y else '-', m0, m1, off))


def run_ice_threads(d, threads):
    run_ice(d, threads)
    return True


def main():
    rep = Report('R-cut-overlap')
    WORK.mkdir(parents=True, exist_ok=True)
    legs = {'r1': r1, 'r2': r2, 'r3': r3, 'r4': r4, 'r5': r5, 'r6': r6, 'r7': r7}
    for name in os.environ.get('ICE_R_LEGS', 'r1 r2 r3 r4 r5 r6 r7').split():
        legs[name](rep)
    rep.close(WORK)


if __name__ == '__main__':
    main()
