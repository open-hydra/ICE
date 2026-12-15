#!/usr/bin/env python3
"""T: clouds at second order on a cut-overlap pair (MUSCL, minmod: the band reconstruction next to the cut), against
the same clouds on the cut block alone (G's grid, its 105/106 faces 400: the control).

The pair is common.cut_pair('box', 2): G = [-0.25, 1] x [0, 1]^2 of cells 1/24, H = [0.27, 0.27 + 8/15] x [0.29,
0.69] x [0.31, 0.71] of cells 0.8 of G's, every face of H a 105 face, G's faces 400 (201 in T2). Volumes are those
ICE holds (H's cells and G's cells but the retired ones, a cut cell's open volume, a group once), as in R. The most
negative density before the floor is the one ICE's line on a cut-overlap mesh gives ("cut-overlap mesh, over the run:
most negative density before the floor X kg/m3 ..., mass the floor added Y kg", R7); a run that floors nothing prints
none.

  T1 the second-order cloud (CutSecondOrderCloud): cloud 4a of R (rho = (1 - r^2/R^2)^2, R = 0.14, centred at (0.3,
     0.4, 0.5), u = (1, 0.5, 0.25)) until t = 0.5, RK2 cfl 0.4: the pair completes, its most negative density before
     the floor at least -1.1e-15, and its error integral, sum V |rho - rho_exact| over G's cells but the retired ones
     (a cut cell's open volume and open part, a group once) and H's cells, rho_exact the cell average of the
     translated cloud (3 Gauss points per direction; a cut cell's open part is its box less its box's part inside
     H), at most 1.02 of the cut block's alone, and that ratio at most the same ratio at first order (measured
     0.855 and 0.975: the pair's finer owner lowers both; a band whose least-squares gradient is zero, the band at
     first order, gives 0.994, below 1.02 but above 0.975); the error per region printed (G outside the cut, G's cut
     cells and groups, H). The dilute cloud, 4a of peak 1e-5 kg/m3, printed
     only: the ratio and the mass left at or below rho_empty (1e-6 kg/m3) on the pair and on G alone.
  T2 the collision (CutCollision): cloud 4b of R (two clouds of R = 0.12 at (0.02, 0.45, 0.5), u = (1, 0, 0), and
     (0.52, 0.45, 0.5), u = (-1, 0, 0)) until t = 0.4, RK2 cfl 0.4, the pair's G periodic (its outer faces 201: the
     pair is closed): the pair completes; its most negative density before the floor at least -1.1e-15; its composite
     mass at the end within 9e-14 of its start, relative, once the mass the floor added is taken off; the largest |u|
     over its cells above rho_empty at most 1 + 1e-12 (the clouds' own speed: an upwind pressureless update keeps a
     mass-weighted mean of its cells' and its inflow faces' velocities); G alone (its outer faces 400) printed.
     The pair is closed because mass leaves a box of 400 faces through the clouds' tails: those of the cloud moving
     +x cross the cut where H's finer cells hold a thinner tail of the other one, pass through H and leave through
     G's face x = 1, 4.6e-9 of the mass by t = 0.4 with minmod and 8.4e-8 at first order; closed, the pair keeps
     its mass to 1.6e-15 or less at every solution, at both orders. On G alone the two clouds share their columns and
     nothing leaves. The blow-up that a rule for empty cells and a bound on the owner's pieces were to stop (a run
     ending on an invalid state, or |u| above 10 m/s) does not occur on this case without them: max |u| over the
     cells above rho_empty is 1.000000000000000.

ICE_BIN selects the binary; ICE_KEEP_WORK keeps work/<legs>/ after a pass; ICE_T_LEGS (default "t1") the legs."""
import importlib.util
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import Report, cut_pair, cut_pair_cells, write_cut_case, run_ice, try_run  # noqa: E402

_spec = importlib.util.spec_from_file_location('r_cut_overlap', str(HERE.parent / 'R-cut-overlap' / 'run.py'))
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)

LEGS = os.environ.get('ICE_T_LEGS', 't1').split()
WORK = HERE / 'work' / '-'.join(LEGS)
COMMENT = 'ICE test/verification/T-cut-second-order/run.py'
RHO_EMPTY = 1e-6
MIN_BOUND = -1.1e-15
MUSCL = {'ICE-Numerics': {'space-reconstruction': 'MUSCL', 'flux-limiter': 'minmod'}}
# 3-point Gauss-Legendre on [-1, 1]: (abscissa, weight)
G3 = ((-(0.6 ** 0.5), 5.0 / 9.0), (0.0, 8.0 / 9.0), (0.6 ** 0.5, 5.0 / 9.0))


def run(d):
    run_ice(d)
    return True


def box_integral(f, ext):
    """the integral of f over the box ext = [(lo, hi)] * 3, 3 Gauss points per direction"""
    h = [0.5 * (e[1] - e[0]) for e in ext]
    m = [0.5 * (e[1] + e[0]) for e in ext]
    s = 0.0
    for xa, wa in G3:
        for ya, wb in G3:
            for za, wc in G3:
                s += wa * wb * wc * f((m[0] + h[0] * xa, m[1] + h[1] * ya, m[2] + h[2] * za))
    return s * h[0] * h[1] * h[2]


def exact_integrals(pair, f):
    """{block: [the integral of f over each cell's part ICE solves, in Tecplot's order]}: a cut cell's open part (its
    box less its part inside H), 0 for a retired cell"""
    H = pair['H']
    lo = [a.lo for a in H]
    hi = [a.hi for a in H]
    out = {}
    for b in ('G', 'H'):
        axes = pair[b]
        vals = []
        for k in range(1, axes[2].n + 1):
            for j in range(1, axes[1].n + 1):
                for i in range(1, axes[0].n + 1):
                    ext = [axes[0].cell(i), axes[1].cell(j), axes[2].cell(k)]
                    c = (i, j, k)
                    cl = pair['cells'][c][0] if b == 'G' and c in pair['cells'] else 0
                    if cl == 2:
                        vals.append(0.0)
                        continue
                    v = box_integral(f, ext)
                    if cl == 1:
                        ins = [(max(ext[a][0], lo[a]), min(ext[a][1], hi[a])) for a in range(3)]
                        if all(e[1] > e[0] for e in ins):
                            v -= box_integral(f, ins)
                    vals.append(v)
        out[b] = vals
    return out


def error_integral(pair, rho, exact, one=False):
    """sum V |rho - rho_exact| (as |V rho - the integral|) per region: G outside the cut, G's cut cells and groups (a
    group once, its members' sums), H; rho {block: per cell}, exact exact_integrals'"""
    G = pair['G']
    n = [a.n for a in G]
    at = lambda c: (c[0] - 1) + n[0] * ((c[1] - 1) + n[1] * (c[2] - 1))      # noqa: E731
    vol = {'G': R.volumes(pair, 'G'), 'H': R.volumes(pair, 'H')}
    if one:
        vol['G'] = [v for _, _, v in cut_pair_cells(pair, 'G')]
        exact = {'G': exact['one']}
    err = {'G': 0.0, 'cut': 0.0, 'H': 0.0}
    done = set()
    for q, c in enumerate((i, j, k) for k in range(1, n[2] + 1) for j in range(1, n[1] + 1)
                          for i in range(1, n[0] + 1)):
        if one:
            err['G'] += abs(vol['G'][q] * rho['G'][q] - exact['G'][q])
            continue
        if vol['G'][q] == 0.0 or c in done:
            continue
        h = pair['hold'].get(c)
        if h is not None:
            m = [x for x, y in pair['hold'].items() if y == h]
            done.update(m)
            V = sum(vol['G'][at(x)] for x in m)
            err['cut'] += abs(V * rho['G'][at(h)] - sum(exact['G'][at(x)] for x in m))
        elif c in pair['cells']:
            err['cut'] += abs(vol['G'][q] * rho['G'][q] - exact['G'][q])
        else:
            err['G'] += abs(vol['G'][q] * rho['G'][q] - exact['G'][q])
    if not one:
        for q, v in enumerate(vol['H']):
            err['H'] += abs(v * rho['H'][q] - exact['H'][q])
    return err


def floor_line(d):
    """(the count of densities floored, the most negative density before the floor, the mass the floor added) of the
    run in d; (0, None, 0) when it floored none; (n, None, None) when it floored n without the cut-overlap line"""
    log = (d / 'log').read_text(errors='replace')
    m = re.search(r'negative densities floored after an update over the run: (\d+)', log)
    if not m:
        return 0, None, 0.0
    c = re.search(r'cut-overlap mesh, over the run: most negative density before the floor\s+(\S+) kg/m3 '
                  r'\(family \d+, block \d+, cell [ 0-9]+\), mass the floor added\s+(\S+) kg', log)
    if not c:
        return int(m.group(1)), None, None
    return int(m.group(1)), float(c.group(1)), float(c.group(2))


def cloud_4a(peak):
    def state(x):
        rho, u, v, w = R.cloud_4a(x)
        return peak * rho, u, v, w
    return state


def translated(state, t):
    def rho(x):
        return state((x[0] - t, x[1] - 0.5 * t, x[2] - 0.25 * t))[0]
    return rho


def t1(rep):
    pair = cut_pair('box', 2)
    t_end = 0.5
    runs, ics = {}, {}
    for peak, label in ((1.0, ''), (1e-5, '-dilute')):
        for order, ini in (('minmod', MUSCL), ('first', None)):
            if peak != 1.0 and order == 'first':
                continue
            for one in (False, True):
                d = WORK / ('t1-4a%s-%s-%s' % (label, order, 'one' if one else 'pair'))
                ics[(peak, order, one)] = write_cut_case(d, pair, cloud_4a(peak), 10 ** 6, t_end, scheme='RK2',
                                                         cfl=0.4, one_block=one, comment=COMMENT, ini=ini)
                runs[(peak, order, one)] = d if try_run(rep, run, d) else None
    exact = {}
    for peak in (1.0, 1e-5):
        f = translated(cloud_4a(peak), t_end)
        exact[peak] = exact_integrals(pair, f)
        exact[peak]['one'] = [box_integral(f, [pair['G'][a].cell(c[a]) for a in range(3)])
                              for c, _, _ in cut_pair_cells(pair, 'G')]
    ratio = {}
    for (peak, order, one), d in runs.items():
        if d is None or one:
            continue
        if runs.get((peak, order, True)) is None:
            continue
        sp, tp = R.solution(d, 'field.tec')
        so, to = R.solution(runs[(peak, order, True)], 'field.tec', blocks=('G',))
        ep = error_integral(pair, {b: sp[b][0] for b in sp}, exact[peak])
        eo = error_integral(pair, {'G': so['G'][0]}, exact[peak], one=True)
        ratio[(peak, order)] = sum(ep.values()) / eo['G']
        tag = 'T1 4a%s, %s' % ('' if peak == 1.0 else ' dilute (peak 1e-5)', order)
        print('   ---- %s: t = %.4f (pair), %.4f (G alone); error integral pair %.4e (G outside the cut %.4e, cut cells '
              'and groups %.4e, H %.4e), G alone %.4e: ratio %.4f'
              % (tag, abs(tp), abs(to), sum(ep.values()), ep['G'], ep['cut'], ep['H'], eo['G'], ratio[(peak, order)]))
        if peak != 1.0:
            lowp = sum(v * r for b in sp for v, r in zip(R.volumes(pair, b), sp[b][0]) if r <= RHO_EMPTY)
            lowo = sum(v * r for (_, _, v), r in zip(cut_pair_cells(pair, 'G'), so['G'][0]) if r <= RHO_EMPTY)
            m0 = R.totals(pair, ics[(peak, order, False)])[0]
            print('   ---- %s: mass at or below rho_empty at the end, pair %.4e kg, G alone %.4e kg (of the cloud\'s '
                  '%.4e kg)' % (tag, lowp, lowo, m0))
    d = runs.get((1.0, 'minmod', False))
    if d is not None:
        n, low, add = floor_line(d)
        rep.check(n == 0 or (low is not None and low >= MIN_BOUND),
                  'T1 4a, minmod, the pair: %s' % ('no density floored' if n == 0 else
                                                    '%d densities floored, the most negative before the floor %s '
                                                    '(bound %.1e), the floor added %s kg'
                                                    % (n, low, MIN_BOUND, add)))
    if (1.0, 'minmod') in ratio and (1.0, 'first') in ratio:
        rep.check(ratio[(1.0, 'minmod')] <= 1.02, 'T1 4a, minmod: error integral of the pair %.4f of G alone\'s '
                  '(bound 1.02)' % ratio[(1.0, 'minmod')])
        rep.check(ratio[(1.0, 'minmod')] <= ratio[(1.0, 'first')], 'T1 4a: that ratio at most its first order\'s, '
                  '%.4f (the band\'s second order)' % ratio[(1.0, 'first')])
    else:
        rep.check(False, 'T1 4a: no ratio (a run failed)')


def t2(rep):
    pair = cut_pair('box', 2)
    # G periodic on the pair: what leaves through one of its outer faces enters through the opposite one (R2); G alone
    # keeps its outer faces 400 (write_cut_case writes no connection for one block)
    pair['codes'][1] = {f: (201 if c == 400 else c) for f, c in pair['codes'][1].items()}
    res = {}
    for one in (False, True):
        d = WORK / ('t2-4b-%s' % ('one' if one else 'pair'))
        ic = write_cut_case(d, pair, R.cloud_4b, 10 ** 6, 0.4, scheme='RK2', cfl=0.4, one_block=one, comment=COMMENT,
                            ini=MUSCL)
        if try_run(rep, run, d) is None:
            continue
        blocks = ('G',) if one else ('G', 'H')
        sol, t = R.solution(d, 'field.tec', blocks=blocks)
        if one:
            vols = {'G': [v for _, _, v in cut_pair_cells(pair, 'G')]}
        else:
            vols = {b: R.volumes(pair, b) for b in blocks}
        m0 = sum(v * r for b in blocks for v, r in zip(vols[b], ic[b][0]))
        m1 = sum(v * r for b in blocks for v, r in zip(vols[b], sol[b][0]))
        umax, at = 0.0, None
        for b in blocks:
            for q, v in enumerate(vols[b]):
                if v == 0.0 or not sol[b][0][q] > RHO_EMPTY:
                    continue
                u = max(abs(sol[b][1 + a][q]) for a in range(3))
                if u > umax:
                    umax, at = u, (b, q)
        n, low, add = floor_line(d)
        res[one] = (t, m0, m1, umax, at, n, low, add)
        print('   ---- T2 4b, %s: t = %.4f, %d densities floored, the most negative before the floor %s, the floor '
              'added %s kg; mass %.15e -> %.15e (drift %.3e of it); max |u| above rho_empty %.15f at %s'
              % ('G alone' if one else 'the pair', abs(t), n, low, add, m0, m1, (m1 - m0) / m0, umax, at))
    if False not in res:
        rep.check(False, 'T2 4b, the pair: no result (the run failed)')
        return
    t, m0, m1, umax, at, n, low, add = res[False]
    rep.check(n == 0 or (low is not None and low >= MIN_BOUND),
              'T2 4b, the pair: %s' % ('no density floored' if n == 0 else
                                       '%d densities floored, the most negative before the floor %s (bound %.1e)'
                                       % (n, low, MIN_BOUND)))
    drift = abs(m1 - m0 - (add or 0.0)) / m0
    rep.check(add is not None and drift <= 9e-14,
              'T2 4b, the pair: composite mass at t = %.3f within %.2e of its start once the floor\'s %s kg are taken '
              'off (bound 9e-14)' % (abs(t), drift, add))
    rep.check(umax <= 1.0 + 1e-12, 'T2 4b, the pair: max |u| over the cells above rho_empty %.15f (bound 1 + 1e-12; '
              'G alone %s)' % (umax, '%.15f' % res[True][3] if True in res else '-'))


def main():
    rep = Report('T-cut-second-order')
    WORK.mkdir(parents=True, exist_ok=True)
    legs = {'t1': t1, 't2': t2}
    for name in LEGS:
        legs[name](rep)
    rep.close(WORK)


if __name__ == '__main__':
    main()
