"""Fast test, end to end: a 411 inlet against the 401 whose kV is the speed ratio of an independent oracle, 413 against
403 likewise. The duct of fast/inlet-delta (1-D, MK, one family of radius 5 um and density 1000 kg/m^3, a uniform gas at
U = 10 m/s along +x, mu = 1.8e-5 Pa s, one-way coupled, drag = Stokes, the inlet on face 1, 400 on face 2), first-order
reconstruction, run to its steady state.

Oracle: under Stokes drag a particle released at rest in the uniform gas, dv/dt = (U - v)/tau, tau = rho_p d^2/(18 mu),
reaches the speed ratio K = v/U over the distance delta with -ln(1 - K) - K = delta/(U tau), solved here by bisection
(independent of the march in W of Lib_Injection). The 401 and 403 records take kV = K printed %.17g.

  (i)   the 411 run (delta = 3e-4 m, K ~ 0.38) and the 401 run with kV = K agree on every field of part-field.tec to the
        march's accuracy (test_injection_ratio J1: ~2e-9 on K): max relative difference below 1e-7; 413 (delta = 5e-4 m,
        K ~ 0.46) against 403 likewise. The residual history is printed, not gated (relative differences of residuals
        near zero mean nothing)
  (ii)  the injected state carries the mass flux of the record whatever delta: rho_gh v_gh = field 1 rho_g U on 411 and
        401, gp on 413 and 403. Read back from the steady state: at first order the flux of the inlet face is Saurel's,
        rho_gh (v_gh + u_1)/2, and that of the face between cells 1 and 2 rho_1 (u_1 + u_2)/2; the steady state makes
        every interior face carry one flux (checked first: spread below 1e-10), so rho_gh v_gh = rho_1 (u_1 + u_2) v_gh /
        (v_gh + u_1), v_gh = K U. The face's own flux over the nominal one, (1 + u_1/v_gh)/2, is printed (the Saurel
        average of the ghost's and the cell's speeds: above 1 wherever the cell is faster than the injection)

RED: a reader that keeps field 2 of a 411 / 413 as kV (delta read as kV, ICE_BIN=<that build>) fails (i) by orders of
magnitude.
"""
import importlib.util
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('inlet_delta', str(HERE.parent / 'inlet-delta' / 'run.py'))
D = importlib.util.module_from_spec(spec)
spec.loader.exec_module(D)
from common import Physics, read_solution, GREEN, RED, RESET, ICE_BIN      # noqa: E402  (path set by inlet-delta)

D.WORK = HERE / 'work'
ITERS = 3000                                 # dt 1e-4 s: 0.3 s, ~19 passes of the duct
TOL_I = 1.0e-7                               # (i): the march's error on K is ~2e-9 (J1)
TOL_II = 1.0e-7                              # (ii): the same error, through v_gh = K U
TOL_STEADY = 1.0e-10                         # spread of the interior face fluxes
DELTA_411, DELTA_413 = 3.0e-4, 5.0e-4
PH = Physics(ug=D.UG)
TAU = D.RHO_AL * (2.0 * D.RINJ)**2 / (18.0 * PH.mu)


def closed_k(g):
    """K of -ln(1 - K) - K = g, by bisection"""
    lo, hi = 0.0, 1.0 - 1.0e-16
    for _ in range(200):
        k = 0.5 * (lo + hi)
        if -math.log(1.0 - k) - k < g:
            lo = k
        else:
            hi = k
    return 0.5 * (lo + hi)


def field(case):
    s = read_solution(str(case.dir / 'OUTPUT' / 'part-field.tec'))
    return s['names'], s['var']


def max_rel(a, b):
    """The largest |a - b| / max(|a|, |b|) over the cells, 0 where both are 0"""
    return max((abs(x - y) / max(abs(x), abs(y)) if (x or y) else 0.0) for x, y in zip(a, b))


def compare(tag, case, case_k):
    """(i): every field of part-field.tec of the run with delta against the run with kV = K"""
    names, va = field(case)
    _, vb = field(case_k)
    worst = [(max_rel(a, b), n) for n, a, b in zip(names, va, vb)]
    top = max(worst)
    print('    %s per field: %s' % (tag, ', '.join('%s %.2e' % (n, r) for r, n in worst)))
    ha = (case.dir / 'OUTPUT' / 'part-residual-history.dat').read_text().split()
    hb = (case_k.dir / 'OUTPUT' / 'part-residual-history.dat').read_text().split()
    num = [(float(x), float(y)) for x, y in zip(ha, hb) if x[:1] in '0123456789-.' and y[:1] in '0123456789-.']
    dres = max([abs(x - y) for x, y in num] or [0.0])
    print('    %s residual history (not gated): %d numbers, max |difference| %.2e' % (tag, len(num), dres))
    return top


def ghost_flux(case, v_gh):
    """(ii): rho_gh v_gh read back from the steady state; the spread of the interior face fluxes; the inlet face's flux"""
    names, v = field(case)
    rho, u = v[names.index('rho_p1')], v[names.index('u_p1')]
    F = [rho[i] * 0.5 * (u[i] + u[i + 1]) for i in range(len(rho) - 1)]
    spread = max(abs(f - F[0]) for f in F) / F[0]
    return F[0] * v_gh / (0.5 * (v_gh + u[0])), spread, F[0]


def check(name, ok, detail):
    return D.report(name, ok, detail)


if __name__ == '__main__':
    print('411 / 413 against the 401 / 403 with kV = K of the Stokes closed form (binary %s)' % ICE_BIN)
    g411, g413 = DELTA_411 / (D.UG * TAU), DELTA_413 / (D.UG * TAU)
    k411, k413 = closed_k(g411), closed_k(g413)
    print('    tau = %.17g s; 411: delta %.3e m, g %.17g, K %.17g; 413: delta %.3e m, g %.17g, K %.17g'
          % (TAU, DELTA_411, g411, k411, DELTA_413, g413, k413))
    m401 = float(D.p401('1.0').split()[0]) * PH.rho_g * D.UG          # field 1 rho_g U [kg/(s m^2)]
    pairs = [('411', 411, D.p401('%.16E' % DELTA_411), '401', 401, D.p401('%.17g' % k411), k411, m401),
             ('413', 413, D.p403('%.16E' % DELTA_413), '403', 403, D.p403('%.17g' % k413), k413, D.GP)]
    rc = 0
    for tag, code, pay, tag_k, code_k, pay_k, k, nominal in pairs:
        a = D.duct('e2e-%s' % tag, code, pay, iters=ITERS, reconstruction='first-order')
        b = D.duct('e2e-%s' % tag_k, code_k, pay_k, iters=ITERS, reconstruction='first-order')
        ra, _ = D.run(a)
        rb, _ = D.run(b)
        if ra or rb:
            rc += check('%s as %s' % (tag, tag_k), False, 'exit %d/%d' % (ra, rb))
            continue
        top = compare(tag, a, b)
        rc += check('(i) %s vs %s' % (tag, tag_k), top[0] < TOL_I,
                    'max relative difference %.2e (%s), tolerance %.0e' % (top[0], top[1], TOL_I))
        for t, c in ((tag, a), (tag_k, b)):
            mg, spread, f12 = ghost_flux(c, k * D.UG)
            err = abs(mg - nominal) / nominal
            rc += check('(ii) %s mass flux' % t, spread < TOL_STEADY and err < TOL_II,
                        'rho_gh v_gh %.12e vs %.12e kg/(s m^2): %.2e (tol %.0e); face-flux spread %.1e (tol %.0e); '
                        'inlet face flux / nominal %.6f' % (mg, nominal, err, TOL_II, spread, TOL_STEADY, f12 / nominal))
    sys.exit(1 if rc else 0)
