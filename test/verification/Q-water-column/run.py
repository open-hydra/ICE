"""Q. Water drops in a column of air - evaporation, freezing, and both.

A 1-D steady column along x: drops of 50 um injected at x = 0 (inlet code 402) into air at one atmosphere, MK closure,
MUSCL with van Leer, local time stepping from the inlet state. The air is frozen (one-way coupling). One line of the
phase file holds the constants of water, as ATLAS would write them, the same in every leg; input.ini selects the models
([ICE-Physics]) and gives the state of the air ([ICE-Evaporation]: lewis-number, vapour-mass-fraction) and the gas cp
for the vapour (vapour-specific-heat = 0):

  water 1 latent-heat=2.4535e6 vapour-molar-mass=18.015 boiling-temperature=293.15 boiling-pressure=2339
          T-melt=273.15 h-fus=3.334e5 cp-solid=2100 T-nuc=253.15

The saturation curve is the Clausius-Clapeyron line through 2339 Pa at 20 C, water's own value, with its latent heat
there: the drops work between -30 and 30 C, far from 100 C.

  Q1  the wet-bulb drop. Drops carried by the air (no slip, Nu = Sh = 2), CEM, injected at the wet-bulb temperature
      T_wb of the model, cp_g Le (T_g - T_wb) = L_v ln(1 + B_M(T_wb)): the heat they receive is what they spend to
      evaporate, so T = T_wb everywhere and d^2 = d_0^2 - K x/u, K = 8 k ln(1 + B_M)/(rho cp_g Le). Air at 30 C, dry
      and at 50 % relative humidity; the humid air must have the higher T_wb and the smaller K.
  Q2  the spray. Drops at 20 C and 5 m/s in dry air at 30 C and 1 m/s: Schiller-Naumann drag, Ranz-Marshall Nu and Sh.
      Mass, velocity and temperature of a drop along x from an RK4 integration of the equations below; n u, constant
      at the faces, is constant at the centres to second order.

        u dm/dx = mdot,   u du/dx = (u_g - u)/tau,   m c u dT/dx = pi d k Nu (T_g - T) + mdot L_v.

  Q3  freezing. Drops at 10 C carried by air at -30 C, solidification = on: the liquid cools through T_m to T_nuc,
      freezes a fraction f0 = c_l (T_m - T_nuc)/h_fus at once and returns to T_m, stays there until f = 1, then the ice
      cools. Closed form in t = x/u, with m, A = pi d k Nu:

        liquid  T = T_g + (T_0 - T_g) exp(-A t/(m c_l))         to T_nuc, at t_n
        plateau T = T_m, f = f0 + A (T_m - T_g)(t - t_n)/(m h_fus)   to f = 1, at t_s
        ice     T = T_g + (T_m - T_g) exp(-A (t - t_s)/(m c_s))

  Q4  evaporation, then freezing, of the same drops. ICE excludes the two models in one material, so two columns follow
      each other: the state that leaves Q1's dry column, the one of its last cell, enters a
      column of air at -30 C with solidification = on. The reference chains the two closed forms from the injection of
      the first column; the number flux must pass through both.
  Q5  both models in one run. Materials "wet" (evaporation = CEM none) and "ice" (solidification = off on), one family
      each, on the same water constants, in a column of two layers: air at 30 C, then at -30 C. The frozen air does not
      couple the families, so each must give the fields of its own single-material run byte for byte. "wet" loses mass
      and "ice" does not; "ice" is liquid in the warm layer and frozen at the outlet. Then one material of two groups
      with evaporation = CEM none: both groups evaporate, as in the run of "wet" alone, and the second word is ignored.

What is not here: ICE has no condensation (a drop whose surface vapour fraction is at or below that of the gas exchanges
no mass), so the chain vapour -> liquid -> ice cannot be run; the liquid is injected.

At steady state the last cell holds the state of the outlet face, not of its centre (points): it is compared there.

Every run is a fixed point (twice the iterations give the same fields), and the mass and the energy its cells exchange
are the change of the fluxes through the column, to round-off (Q2, Q3).

Tolerances, with what was measured:
  Q1, Q2  second order in the mean error before the outlet (OUTLET): 1.96 to 2.04, at least 1.8 asked. The largest error
          of Q2's mass is where its bulk density has its maximum (the drops slow down, then evaporate), where van Leer's
          limiter is first order: 1.0e-5 of m_0 on the finest grid; the bound is 1e-4.
  Q3, Q4  the liquid (cells up to 2 dx before the front) 3.9e-3 and 1.0e-2 K, bounds 1e-2 and 2e-2 K. The front falls in
          one cell, so the states after it are shifted by a fraction of one: at most 0.32 of a cell, bound one cell.
"""
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import Case, Report, inlet_payload, try_run                        # noqa: E402

WORK = HERE / 'work'
RHO, U, V, W, T, N, F, CHI = range(8)
RU, PATM = 8314.46, 101325.0                  # Lib_Evaporation's

# --- Water ---------------------------------------------------------------------------------
RHO_L, CL = 1000.0, 4184.0
LV, MV, TB, PB = 2.4535e6, 18.015, 293.15, 2339.0
TM, HF, CS, TN = 273.15, 3.334e5, 2100.0, 253.15
CONSTANTS = ('latent-heat=%r vapour-molar-mass=%r boiling-temperature=%r boiling-pressure=%r '
             'T-melt=%r h-fus=%r cp-solid=%r T-nuc=%r' % (LV, MV, TB, PB, TM, HF, CS, TN))

# --- Air and drops --------------------------------------------------------------------------
R_G, GAM, MU, KG, LE = 287.05, 1.4, 1.8e-5, 0.026, 0.86
CPG = GAM * R_G / (GAM - 1.0)
MG = RU / R_G
T_WARM, T_COLD = 303.15, 243.15
UG, D0, ALPHA = 1.0, 50.0e-6, 1.0e-5
# The local step: CFL 0.8, at most DT. The sources are explicit, and the temperature of an evaporating drop relaxes in
# m c/(A (1 + L_v/(cp_g Le) d ln(1 + B_M)/dT)), about 4 ms for the smallest drop here; RK2 is stable up to twice that.
DT = 2.0e-3
EVAP = {'evaporation': 'CEM', 'lewis-number': LE, 'vapour-specific-heat': 0.0}


def mass_of(d):
    return RHO_L * math.pi / 6.0 * d ** 3


def size_of(m):
    return (6.0 * m / (math.pi * RHO_L)) ** (1.0 / 3.0)


def psat(Tp):
    return PB * math.exp(-LV * MV / RU * (1.0 / Tp - 1.0 / TB))


def mass_fraction(p_v):
    x = p_v / PATM
    return x * MV / (x * MV + (1.0 - x) * MG)


def log1p_bm(Tp, yinf):
    ys = mass_fraction(psat(Tp))
    return math.log(1.0 + (ys - yinf) / (1.0 - ys)) if ys > yinf else 0.0


def wet_bulb(Tg, yinf):
    """The root of cp_g Le (T_g - T) = L_v ln(1 + B_M(T)), by bisection."""
    lo, hi = 250.0, Tg
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if CPG * LE * (Tg - mid) > LV * log1p_bm(mid, yinf):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
#  The column
# ---------------------------------------------------------------------------

def steps(nx, L):
    """Iterations to the steady state: three times the passage of the column, in cells or in steps of DT."""
    return max(5 * nx, int(math.ceil(3.0 * L / UG / DT)))


def column(label, nx, L, Tg, T0, physics, u0=UG, d0=D0, flux=None, lines=None, solid=(False,), iters=None):
    """The steady column: Tg a number or a function of x, the drops' mass flux flux (default ALPHA RHO_L u0). solid
    says which families carry f and chi (their fields start from the injected state)."""
    case = Case(WORK / label.lower(), nx=nx, Lx=L)
    flux = ALPHA * RHO_L * u0 if flux is None else flux
    rho0 = flux / u0
    nfam = len(solid)
    case.nfamilies = nfam
    names = ['%s%d' % (s, p) for p in range(1, nfam + 1) for s in ('rp', 'up', 'vp', 'wp', 'Tp', 'np')]
    case.write_ic(names, [rho0, u0, 0.0, 0.0, T0, rho0 / mass_of(d0)] * nfam)
    temp = Tg if callable(Tg) else (lambda x: Tg)
    case.gas(rho=lambda x: PATM / (R_G * temp(x)), u=UG, v=0.0, w=0.0, T=temp, R=R_G, gam=GAM, k=KG, mu=MU)
    case.boundaries('extrapolation', inlets=[inlet_payload(flux, u0, T0, 0.5 * d0)] * nfam)
    case.phase(*(lines or ('water 1 ' + CONSTANTS,)))
    if nfam > 1:
        case.properties_zones(200, 400, [dict(cp=CL, rho=RHO_L, zone=s.split()[0]) for s in lines])
    phys = dict(physics)
    drag, heat = phys.pop('drag', 'NoDrag'), phys.pop('heat', 'Stokes')
    case.ini(iters=iters or steps(nx, L), cfl=0.8, rk='RK2', dt_max=DT, drag=drag, heat=heat, rho_al=RHO_L, cs=CL, physics=phys,
             numerics={'time-accurate': False}, closures=('MK',) * nfam)
    return case


def fixed(rep, label, build):
    """The solution of build(label), and a check that it is a fixed point: a run of twice the iterations plus one gives
    the same fields. None when ICE failed."""
    case = build(label)
    sol = try_run(rep, case.run)
    if sol is None:
        return None, None
    twin = try_run(rep, build(label + '-twin', 2).run)
    if twin is None:
        return None, None
    worst = max(max(abs(a - b) for a, b in zip(x, y)) / max(max(abs(b) for b in y), 1.0e-30)
                for x, y in zip(sol['var'], twin['var']))
    rep.check(worst <= 1.0e-11, '%s: a fixed point (the fields move by %.1e with twice the iterations)' % (label, worst))
    return case, sol


OUTLET = 8                                    # the cells next to the outlet, left out of the orders


def points(case):
    """Where the cells of a steady column hold the solution: their centres, but the outlet face for the last one.
    The outlet (code 400) carries the state of the last cell out, so the steady balance of that cell sets it to the
    state at the face. The half cell it is off its centre also changes the slopes of the cells before it: their error
    is first order, 7 % of the change over a cell in the next one, then 3 % and 1 % (OUTLET leaves them out)."""
    return case.xc[:-1] + [case.Lx]


def outlet_check(rep, label, values, refs):
    """The cells of the outlet: each within a tenth of the change over a cell (the first-order error above)."""
    cell = abs(refs[-1] - refs[-2]) / 1.5
    worst = max(abs(a - b) for a, b in zip(values[-OUTLET:], refs[-OUTLET:])) / cell
    rep.check(worst <= 0.1, '%s: the cells of the outlet to %.3f of the change over a cell' % (label, worst))


def sizes(sol):
    return [size_of(r / n) for r, n in zip(sol['var'][RHO], sol['var'][N])]


def mean(errors):
    return sum(abs(e) for e in errors) / len(errors)


def flux_error(sol, ref):
    return max(abs(u * n / ref - 1.0) for u, n in zip(sol['var'][U], sol['var'][N]))


def number_flux(rep, label, sol, ref):
    """At a constant velocity n u is constant to round-off."""
    worst = flux_error(sol, ref)
    rep.check(worst <= 1.0e-9, '%s: the number flux n u is constant (worst %.1e)' % (label, worst))


def order_check(rep, label, errs, floor):
    """Errors on grids refined by 2: the last order at least floor."""
    p = math.log(errs[-2] / errs[-1], 2.0)
    print('       %s: errors %s, last order %.2f' % (label, ' '.join('%.3e' % e for e in errs), p))
    rep.check(p >= floor, '%s: order %.2f (at least %.1f)' % (label, p, floor))


# ---------------------------------------------------------------------------
#  Q1 - the wet-bulb drop
# ---------------------------------------------------------------------------

L1 = 1.0


def q1_run(rep, label, nx, yinf, t_wb):
    return fixed(rep, label, lambda tag, k=1: column(tag, nx, L1, T_WARM, t_wb, dict(EVAP, **{
        'vapour-mass-fraction': yinf}), iters=steps(nx, L1) * k + (k - 1)))


def q1(rep):
    out = {}
    for tag, rh in (('dry', 0.0), ('humid', 0.5)):
        yinf = mass_fraction(rh * psat(T_WARM)) if rh > 0.0 else 0.0
        t_wb = wet_bulb(T_WARM, yinf)
        K = 8.0 * KG * log1p_bm(t_wb, yinf) / (RHO_L * CPG * LE)
        out[tag] = (t_wb, K)
        print('   Q1  %s air at %.2f K: T_wb %.4f K, K %.4e m^2/s, d^2 at the outlet %.3f of d_0^2'
              % (tag, T_WARM, t_wb, K, 1.0 - K * L1 / UG / D0 ** 2))
        errs = []
        for nx in (50, 100, 200):
            label = 'Q1-%s-%d' % (tag, nx)
            case, sol = q1_run(rep, label, nx, yinf, t_wb)
            if sol is None:
                return
            d = sizes(sol)
            ref = [D0 ** 2 - K * x / UG for x in points(case)]
            errs.append(mean([a * a - b for a, b in zip(d, ref)][:-OUTLET]) / D0 ** 2)
            outlet_check(rep, label, [a * a for a in d], ref)
            dT = max(abs(t - t_wb) for t in sol['var'][T])
            rep.check(dT <= 1.0e-7, '%s: T = T_wb in every cell (worst %.1e K)' % (label, dT))
            number_flux(rep, label, sol, ALPHA * RHO_L * UG / mass_of(D0))
        order_check(rep, 'Q1 %s, mean error of d^2 over d_0^2' % tag, errs, 1.8)
        rep.check(errs[-1] <= 1.0e-4, 'Q1 %s: d^2 on its line to %.1e of d_0^2' % (tag, errs[-1]))
    rep.check(out['humid'][0] > out['dry'][0] and out['humid'][1] < out['dry'][1],
              'Q1: humid air has the higher wet-bulb temperature and the slower evaporation')


# ---------------------------------------------------------------------------
#  Q2 - the spray: drag, heat and mass with slip
# ---------------------------------------------------------------------------

L2, U2, T2 = 0.2, 5.0, 293.15


def spray_rates(y):
    """d(m, u, T)/dx of a drop."""
    m, u, Tp = y
    d, slip = size_of(m), abs(u - UG)
    rho_g = PATM / (R_G * T_WARM)
    re = rho_g * slip * d / MU
    pr = MU * CPG / KG
    nu = 2.0 + 0.6 * math.sqrt(re) * pr ** (1.0 / 3.0)
    sh = 2.0 + 0.6 * math.sqrt(re) * (pr * LE) ** (1.0 / 3.0)
    mdot = -math.pi * d * KG / (CPG * LE) * sh * log1p_bm(Tp, 0.0)
    rate = 18.0 * MU / (RHO_L * d * d) * (1.0 + 0.15 * re ** 0.687)
    return (mdot / u, (UG - u) * rate / u, (math.pi * d * KG * nu * (T_WARM - Tp) + mdot * LV) / (m * CL * u))


def spray(xs):
    """The state (m, u, T) at the increasing positions xs, by RK4 with steps of 2e-5 m or less."""
    y, x, out = (mass_of(D0), U2, T2), 0.0, []
    for target in xs:
        steps = max(1, int(math.ceil((target - x) / 2.0e-5)))
        h = (target - x) / steps
        for _ in range(steps):
            k1 = spray_rates(y)
            k2 = spray_rates([a + 0.5 * h * b for a, b in zip(y, k1)])
            k3 = spray_rates([a + 0.5 * h * b for a, b in zip(y, k2)])
            k4 = spray_rates([a + h * b for a, b in zip(y, k3)])
            y = tuple(a + h / 6.0 * (b1 + 2.0 * b2 + 2.0 * b3 + b4)
                      for a, b1, b2, b3, b4 in zip(y, k1, k2, k3, k4))
        x = target
        out.append(y)
    return out


def balances(rep, label, sol, ms, dx):
    """The mass and the energy the cells exchange, from the rates above at the state of each cell, against the fluxes
    through the column: at steady state the scheme conserves both to round-off. Saurel's flux carries the upwind state,
    the injected one at the inlet, at the mean of the two velocities of the face: where the drops slow down, the
    inlet face passes the prescribed flux to second order only, every conserved quantity by the same factor. The drops
    are conserved, so that factor is the number flux that leaves over the injected one."""
    r, u, temp, n = (sol['var'][i] for i in (RHO, U, T, N))
    energy = lambda v, t: CL * t + 0.5 * v * v                               # noqa: E731
    mass = heat = 0.0
    for m, v, t, k in zip(ms, u, temp, n):
        dm, du, dT = (v * rate for rate in spray_rates((m, v, t)))           # along the path of the drop, in time
        mass += k * dm * dx
        heat += k * (m * CL * dT + dm * energy(v, t) + m * v * du) * dx
    g_in, g_out = mass_of(D0) * n[-1] * u[-1], r[-1] * u[-1]
    e_in, e_out = g_in * energy(U2, T2), g_out * energy(u[-1], temp[-1])
    off_m, off_e = abs(mass / (g_out - g_in) - 1.0), abs(heat / (e_out - e_in) - 1.0)
    rep.check(max(off_m, off_e) <= 1.0e-8, '%s: the mass and the energy exchanged are the change of the fluxes '
              '(off %.1e, %.1e)' % (label, off_m, off_e))


def q2(rep):
    phys = dict(EVAP, drag='Schiller-Naumann', heat='Ranz-Marshall', **{'vapour-mass-fraction': 0.0})
    errs = {'m': [], 'u': [], 'T': [], 'n u': []}
    print('   Q2  the spray: %.1f m/s in air at %.1f m/s, %.2f K in %.2f K' % (U2, UG, T2, T_WARM))
    for nx in (100, 200, 400):
        label = 'Q2-%d' % nx
        case, sol = fixed(rep, label, lambda tag, k=1: column(tag, nx, L2, T_WARM, T2, phys, u0=U2,
                                                              iters=steps(nx, L2) * k + (k - 1)))
        if sol is None:
            return
        ref = spray(points(case))
        ms = [r / n for r, n in zip(sol['var'][RHO], sol['var'][N])]
        worst = {}
        for key, values, i, scale in (('m', ms, 0, mass_of(D0)), ('u', sol['var'][U], 1, U2 - UG),
                                      ('T', sol['var'][T], 2, T_WARM - T2)):
            e = [(a - y[i]) / scale for a, y in zip(values, ref)][:-OUTLET]
            errs[key].append(mean(e))
            worst[key] = max(abs(x) for x in e)
        outlet_check(rep, label, ms, [y[0] for y in ref])
        balances(rep, label, sol, ms, L2 / nx)
        errs['n u'].append(flux_error(sol, ALPHA * RHO_L * U2 / mass_of(D0)))
        if nx == 400:
            print('       outlet: u %.4f m/s (reference %.4f), T %.4f K (%.4f), m/m_0 %.6f (%.6f)'
                  % (sol['var'][U][-1], ref[-1][1], sol['var'][T][-1], ref[-1][2], ms[-1] / mass_of(D0),
                     ref[-1][0] / mass_of(D0)))
    for key, name in (('m', 'mass'), ('u', 'velocity'), ('T', 'temperature'), ('n u', 'number flux')):
        order_check(rep, 'Q2 %s, %s error' % (name, 'mean' if key in worst else 'largest'), errs[key], 1.8)
        if key in worst:
            rep.check(worst[key] <= 1.0e-4, 'Q2 %s: every cell before the outlet to %.1e of its scale' % (name, worst[key]))


# ---------------------------------------------------------------------------
#  Q3 - freezing
# ---------------------------------------------------------------------------

def freezing_times(d, T0, Tg=T_COLD):
    """(tau_l, t_n, f0, rate of f, t_s, tau_s) of a drop of diameter d from T0."""
    m, A = mass_of(d), 2.0 * math.pi * d * KG
    tau_l = m * CL / A
    t_n = tau_l * math.log((T0 - Tg) / (TN - Tg))
    f0 = CL * (TM - TN) / HF
    rate = A * (TM - Tg) / (m * HF)
    return tau_l, t_n, f0, rate, t_n + (1.0 - f0) / rate, m * CS / A


def freezing(t, d, T0, Tg=T_COLD):
    """(T, f) after the time t in air at Tg."""
    tau_l, t_n, f0, rate, t_s, tau_s = freezing_times(d, T0, Tg)
    if t < t_n:
        return Tg + (T0 - Tg) * math.exp(-t / tau_l), 0.0
    if t < t_s:
        return TM, f0 + rate * (t - t_n)
    return Tg + (TM - Tg) * math.exp(-(t - t_s) / tau_s), 1.0


def freezing_checks(rep, label, case, sol, d, T0):
    """The four regimes of a freezing column against the closed form, the cells within 2 dx of an event left out."""
    dx = case.Lx / case.nx
    tau_l, t_n, f0, rate, t_s, tau_s = freezing_times(d, T0)
    x_n, x_s = UG * t_n, UG * t_s
    temp, frac = sol['var'][T], sol['var'][F]
    first = next((i for i, f in enumerate(frac) if f > 0.0), None)
    print('       %s: nucleation at %.4f m (first frozen cell centred at %.4f m), frozen at %.4f m, outlet %.4f K'
          % (label, x_n, case.xc[first] if first is not None else float('nan'), x_s, temp[-1]))
    rep.check(first is not None and abs(case.xc[first] - x_n) <= 1.5 * dx,
              '%s: the nucleation front within 1.5 cells of the closed form' % label)
    liquid = plateau = ice = 0.0
    shift = 2.0 * dx / UG
    for x, t, f in zip(points(case), temp, frac):
        T_ref, f_ref = freezing(x / UG, d, T0)
        if x < x_n - 2.0 * dx:
            liquid = max(liquid, abs(t - T_ref))
        elif x_n + 2.0 * dx < x < x_s - 2.0 * dx:
            plateau = max(plateau, abs(t - TM) * 1.0e3, abs(f - f_ref) / (rate * shift))
        elif x > x_s + 2.0 * dx:
            ice = max(ice, abs(t - T_ref) / ((TM - T_COLD) / tau_s * shift) + abs(f - 1.0) * 1.0e6)
    return liquid, plateau, ice


def q3(rep):
    T0, L = 283.15, 0.4
    tau_l, t_n, f0, rate, t_s, tau_s = freezing_times(D0, T0)
    print('   Q3  from %.2f K in air at %.2f K: t_n %.4f s, f0 %.4f, t_s %.4f s, tau_s %.4f s'
          % (T0, T_COLD, t_n, f0, t_s, tau_s))
    liq = []
    for nx in (100, 200, 400):
        label = 'Q3-%d' % nx
        case, sol = fixed(rep, label, lambda tag, k=1: column(tag, nx, L, T_COLD, T0, {'solidification': 'on'},
                                                              solid=(True,), iters=steps(nx, L) * k + (k - 1)))
        if sol is None:
            return
        liquid, plateau, ice = freezing_checks(rep, label, case, sol, D0, T0)
        liq.append(liquid)
        print('       %s: liquid %.2e K, plateau and ice %.2f and %.2f of a shift of two cells'
              % (label, liquid, plateau, ice))
        rep.check(plateau <= 0.5, '%s: the plateau at T_m, f within a shift of one cell' % label)
        rep.check(ice <= 0.5, '%s: the ice, f = 1 and T within a shift of one cell' % label)
        number_flux(rep, label, sol, ALPHA * RHO_L * UG / mass_of(D0))
        same = max(abs(d / D0 - 1.0) for d in sizes(sol))
        rep.check(same <= 1.0e-9, '%s: freezing keeps the mass of the drops (worst %.1e)' % (label, same))
        # the heat the cells give the air, against the fall of the drops' energy from the inlet to the outlet
        A, temp = 2.0 * math.pi * D0 * KG, sol['var'][T]
        given = sum(A * (x - T_COLD) for x in temp) * L / nx / UG / mass_of(D0)
        lost = CL * (T0 - TM) + HF + CS * (TM - temp[-1])
        rep.check(abs(given / lost - 1.0) <= 1.0e-8, '%s: the heat given to the air, %.6e J/kg, is the fall of the '
                  'energy of the drops, heat of fusion included (off %.1e)' % (label, given, abs(given / lost - 1.0)))
    order_check(rep, 'Q3 liquid, largest error [K]', liq, 1.6)
    rep.check(liq[-1] <= 1.0e-2, 'Q3: the liquid to %.1e K on the finest grid' % liq[-1])


# ---------------------------------------------------------------------------
#  Q4 - evaporation, then freezing
# ---------------------------------------------------------------------------

def q4(rep):
    t_wb = wet_bulb(T_WARM, 0.0)
    K = 8.0 * KG * log1p_bm(t_wb, 0.0) / (RHO_L * CPG * LE)
    case, sol = q1_run(rep, 'Q4-warm', 200, 0.0, t_wb)
    if sol is None:
        return
    r, n, u, t = (sol['var'][i] for i in (RHO, N, U, T))
    # what leaves the column is the state of its last cell (points)
    face = [v[-1] for v in (r, n, u, t)]
    d1, flux = size_of(face[0] / face[1]), face[0] * face[2]
    d_ref = math.sqrt(D0 ** 2 - K * L1 / UG)
    print('   Q4  leaving the warm column: d %.4f um (closed form %.4f), T %.4f K' % (d1 * 1e6, d_ref * 1e6, face[3]))
    rep.check(abs(d1 / d_ref - 1.0) <= 1.0e-4, 'Q4: the drops leave the warm column with the size of the closed form '
              '(off %.1e)' % abs(d1 / d_ref - 1.0))
    nx = 400
    case, sol = fixed(rep, 'Q4-cold', lambda tag, k=1: column(
        tag, nx, 0.2, T_COLD, face[3], {'solidification': 'on'}, d0=d1, flux=flux, solid=(True,),
        iters=steps(nx, 0.2) * k + (k - 1)))
    if sol is None:
        return
    # the reference knows only the injection of the first column
    liquid, plateau, ice = freezing_checks(rep, 'Q4', case, sol, d_ref, t_wb)
    print('       Q4: liquid %.2e K, plateau and ice %.2f and %.2f of a shift of two cells' % (liquid, plateau, ice))
    rep.check(liquid <= 2.0e-2 and plateau <= 0.5 and ice <= 0.5,
              'Q4: the evaporated drops freeze as the chained closed form says')
    number_flux(rep, 'Q4', sol, ALPHA * RHO_L * UG / mass_of(D0))
    rep.check(sol['var'][F][-1] == 1.0, 'Q4: ice at the outlet')


# ---------------------------------------------------------------------------
#  Q5 - two materials in one column of two layers
# ---------------------------------------------------------------------------

def q5(rep):
    nx, L = 200, 0.6
    air = lambda x: T_WARM if x < 0.5 * L else T_COLD                        # noqa: E731
    wet, ice = 'wet 1 ' + CONSTANTS, 'ice 1 ' + CONSTANTS
    T0 = 293.15
    print('   Q5  "wet" (evaporation = CEM none) and "ice" (solidification = off on), air at %.2f then %.2f K'
          % (T_WARM, T_COLD))

    def keys(*models):
        """The evaporation keys, one value per material."""
        return {k: ' '.join(['%r' % v] * len(models))
                for k, v in (('lewis-number', LE), ('vapour-specific-heat', 0.0), ('vapour-mass-fraction', 0.0))}

    both = column('Q5-both', nx, L, air, T0, dict(keys(0, 0), evaporation='CEM none', solidification='off on'),
                  lines=(wet, ice), solid=(False, True))
    sol = try_run(rep, both.run)
    alone = {}
    for tag, line, models, solid in (('wet', wet, {'evaporation': 'CEM'}, False),
                                     ('ice', ice, {'solidification': 'on'}, True)):
        case = column('Q5-' + tag, nx, L, air, T0, dict(keys(0), **models), lines=(line,), solid=(solid,))
        alone[tag] = try_run(rep, case.run)
    if sol is None or None in alone.values():
        return
    rep.check(sol['var'][:6] == alone['wet']['var'], 'Q5: "wet" has the fields of its own run, value for value')
    rep.check(sol['var'][6:] == alone['ice']['var'], 'Q5: "ice" has the fields of its own run, value for value')
    m_wet = [size_of(r / n) / D0 for r, n in zip(sol['var'][0], sol['var'][5])]
    m_ice = [size_of(r / n) / D0 for r, n in zip(sol['var'][6], sol['var'][11])]
    frac = sol['var'][12]
    print('       outlet: d/d_0 of "wet" %.5f, of "ice" %.12f; f of "ice" %.6f' % (m_wet[-1], m_ice[-1], frac[-1]))
    rep.check(m_wet[-1] < 0.99 and all(b <= a for a, b in zip(m_wet, m_wet[1:])), 'Q5: "wet" shrinks all along')
    rep.check(max(abs(x - 1.0) for x in m_ice) <= 1.0e-9, 'Q5: "ice" keeps its mass')
    rep.check(max(frac[:nx // 2]) == 0.0 and frac[-1] == 1.0, 'Q5: "ice" is liquid in the warm layer, frozen at the '
              'outlet')
    log = (both.dir / 'log').read_text()
    rep.check('WARNING' not in log, 'Q5: no warning: no constant is given by both files')

    # One material of two groups: its model is that of both, and the word beyond the materials is ignored
    two = column('Q5-groups', nx, L, air, T0, dict(keys(0), evaporation='CEM none'),
                 lines=('wet 2 ' + CONSTANTS,), solid=(False, False))
    sol = try_run(rep, two.run)
    if sol is None:
        return
    for p, fields in ((1, sol['var'][:6]), (2, sol['var'][6:])):
        rep.check(fields == alone['wet']['var'], 'Q5: group %d of a material of two, evaporation = CEM none, has the '
                  'fields of the evaporating run, value for value' % p)
    rep.check('used: CEM; ignored: none' in (two.dir / 'log').read_text(), 'Q5: the ignored word is warned of')


def main():
    rep = Report('Q. Water drops in a column of air')
    q1(rep)
    q2(rep)
    q3(rep)
    q4(rep)
    q5(rep)
    rep.close(WORK)


if __name__ == '__main__':
    main()
