"""L. Several materials - each family on its own material, tokens, inlet records per family.

INPUT/phase.txt names the materials, one line each, "<name> <groups> [key=value ...]",
and the families map onto them in that order (material-major). The property table gives
one zone per material. Every leg below runs two or three MK families side by side in one
case, so a family that reads another family's material, model or inlet is seen directly.

  L1   heating. Two families with the same state (rho_p, n) at rest, T_p = 300 K, in a gas
       at rest at 400 K; heat-transfer = Stokes (Nu = 2), drag = NoDrag, emissivity 0.
       Materials A (cp 1000, rho 2000) and B (cp 2000, rho 1000), phase "A 1" / "B 1".
       ICE recovers Rp = (3 rho_p / (4 pi n rho_mat))^(1/3) from the state, so each family
       relaxes as T_g + (T_0 - T_g) exp(-t/tau) with its own
           tau = rho_p cp / (4 pi k Rp n),
       tau_B / tau_A = 2 (1/2)^(1/3) = 1.587. At t = tau_A a family that heats with the
       other material is off by 0.165 of the initial gap.
  L1b  the same with "A 2" / "B 1" and three families: families 1 and 2 are A, 3 is B.
  L1c  control: "A 2", one zone (A), two families; every binary passes it.
  L2   tokens. "A 1 evaporation=CEM" / "B 1", [ICE-Physics] evaporation absent (default
       none): family A follows the CEM d-squared slope of case F (frozen T_p, cp 1e12),
       family B keeps rho_p and n to the last bit (the solution file prints 17 digits, which give the double back).
       L2b: the same case with evaporation = none
       written out gives the same field.tec byte for byte. L2d: evaporation = CEM in
       the INI and "B 1 evaporation=none": A evaporates, B does not.
  L2c  the token alone: one material, "A 1 evaporation=CEM", no table and no INI model.
  L2e  control: one material, no token, evaporation = CEM in the INI.
  L2f  boiling temperature per material. "A 1 evaporation=CEM" / "B 1 evaporation=CEM", two
       zones of the same material, boiling-temperature = 373.15 403.15. L2g: the same values
       under the alias Tboil give L2f's field.tec byte for byte. L2h: control, the two
       values swapped change it, so each value reaches its own material.
  L3   inlet records per family. One material, "A 2", an empty domain, code-402 inlets
       on face 1 (mass flux 0.01 kg/(s m^2), 10 m/s, 300 K) in ATLAS's order: the records
       of family 1 (radius 10 um), then those of family 2 (20 um). No coupling, so both
       families move identically and only n differs: n_1/n_2 = (r_2/r_1)^3 = 8 in the
       cells the inlet has filled. L3c: control, both radii 10 um, ratio 1.
  L3b  two mesh blocks (20 and 12 cells), ATLAS's order: mesh block, then family, then
       faces. Block 1 has radii 10/20 um, block 2 20/10 um: ratio 8 and 1/8.
       L3d: control, the same two blocks with one record per face (fanned out),
       10 um in block 1 and 20 um in block 2 for both families: ratio 1 in each.
  L4   inlet density. "A 1" / "B 1", rho 2000 and 1000 in the table, no INI density, one
       inlet record per face for both families (10 um): each family's n_p is its
       rho_p / (rho_mat 4/3 pi r^3) with its own rho_mat, so n_1/n_2 = 1/2.
       L4c: control, "A 2" with one zone (rho 2000).
  L5   vapour columns per material. "A 1 evaporation=d2-law" / "B 1 evaporation=d2-law", case F's
       frozen cloud, one table on 250..1000 K with case F's Psat curve in both zones; zone A
       carries Lv = 2.0e6 J/kg, Mv = 18.015 and Cpv = 1900 columns, zone B the three columns at
       zero, and latent-heat = 0 2.26e6, vapour-molar-mass = 0 18.015 in [ICE-Physics]: family A
       follows the d-squared slope with L_v = 2.0e6 from its columns, family B the one with
       2.26e6 from the INI (K_A/K_B = 1.116, so a column given to the wrong material, or
       ignored, misses by 11.6 %).
  L6   the 401 inlet of several families. One material, "A 2", L3's mesh in a uniform gas
       (1.2 kg/m^3, 10 m/s, 300 K), code-401 records on face 1 in ATLAS's order: family 1 with
       krho = 0.2, then family 2 with krho = 0.1, kV = kT = 1, both 10 um; family i starts with a
       content of 1e-4 krho_i kg/m^3 at 10 m/s. Family i takes krho_i/(1 - sum_j krho_j) of the
       gas flow, IGLOO's mixture rule: rho_p1/rho_p2 = 2 in every cell and, in cell 1,
       rho_pi/rho_g = 0.2/0.7 and 0.1/0.7 (a family loaded as if alone, krho_i/(1 - krho_i), gives
       the ratio 2.25 in the cells the inlet fills, and 0.25 and 0.111 in cell 1).
  L6c  control: one family, "A 1", krho = 0.2: rho_p/rho_g = 0.25 in cell 1, where the two rules agree.
  L6r  refusals: L6 with krho = 0.6 and 0.5 (a sum of 1.1: field 1, krho/(1 - 1.1), is negative; ATLAS
       stops on such a sum before) and with 0.2 and -0.1 (a negative krho) stop the setup on a negative
       field 1; L6's records without their 10th field G (a file of an ATLAS before the mixture rule
       over the dispersed phases, field 1 krho) stop it on the missing G.
  L6g  G, the 10th field (the gp of the cell's 402/403 records, summed over the dispersed phases): "A 1",
       krho = 0.2 (field 1 0.25), G = rho_g U = 12 kg/(s m^2): the family takes 0.25 (rho_g U + G) through
       the face, so cell 1 holds rho_p/rho_g = 0.25 (1 + G/(rho_g U)) = 0.5 (0.25 without the G term).
  L6z  L6g in a gas at rest: the injection has no normal speed and G is not divided by it, so the run
       ends with every density finite and gives the field.tec of the same record with G = 0 byte for
       byte (G/0 gives an infinite ghost density, and ICE stops on the NaN it makes).

Tolerances.
  L1: RK2 on y' = -y/tau is exact to (dt/tau)^3/6 per step, so after t = tau with
      dt = tau_A/1000 the error is (t/tau)(dt/tau)^2/6 |T - T_g| <= 6e-8 of the initial
      gap; the tolerance, 1e-6 of the gap, is 16 times that and 1.6e5 below the signal.
  L2: case F's 1e-6 on the d-squared slope, which F's own CEM leg meets at 1.6e-8 (the
      same arithmetic: a constant table cp returns the INI value's number). B: exact.
      L2g, L2h: byte comparisons of two runs of one binary.
  L5: the same 1e-6 on each family's d-squared slope (case F's d2-law leg meets 7e-10).
  L3, L4: r_2 = 2 r_1 and rho_A = 2 rho_B are exact in binary, the flux and the limiter
      are homogeneous of degree 1 in n, and the inlet formula divides by rho_mat r^3, so
      n_1/n_2 is exact up to the initial content (1e-20 kg/m^3 against 1e-3 at the inlet).
      The per-family value n rho_mat 4/3 pi r^3 / rho_p = 1 carries a few roundings.
      1e-12 bounds both. A cell counts as filled at rho_p >= rho_in / 2.
  L6: the content keeps every cell above ICE's empty-cell threshold (rho_empty, 1e-6 kg/m^3,
      below which the reconstruction is first order: a switch that is not scale-free) and starts
      in the ratio of the inlet (0.2 = 2 x 0.1 in binary), so through a flux and a limiter
      homogeneous of degree one the two families' fields stay proportional: 1e-12 in every cell.
      Cell 1 against the oracle at 1e-3 relative: the two rules differ there by 12.5 % and
      22.2 %, 125 and 222 times that. L6g: the same bound on cell 1 (the same mechanism, one family);
      the G term left out misses by 50 %.
"""
import importlib.util
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import (Case, Report, bc_rows, inlet_payload, linspace, read_solution,   # noqa: E402
                    run_ice, try_run, write_tec_blocks)

# Case F's evaporation oracle, loaded under its own name
_spec = importlib.util.spec_from_file_location('F_evaporation', str(HERE.parent / 'F-evaporation' / 'run.py'))
F = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(F)

WORK = HERE / 'work'
RHO, U, V, W, T, N = range(6)
NV = 6                                   # MK variables per family

# --- L1: heating ------------------------------------------------------------------
TG1, TP1 = 400.0, 300.0
RHO_G1, R1, GAM1, K1, MU1 = 1.2, 287.05, 1.4, 0.026, 1.8e-5
DP1, ALPHA1, RHO_REF1 = 1.0e-4, 1.0e-3, 2000.0
MAT_A = dict(cp=1000.0, rho=2000.0, zone='A')
MAT_B = dict(cp=2000.0, rho=1000.0, zone='B')
TOL_T = 1.0e-6

# --- L3, L4: inlets ---------------------------------------------------------------
GP, U_IN, T_IN = 0.01, 10.0, 300.0      # mass flux [kg/(s m^2)], speed, temperature
RHO_IN = GP / U_IN
R_SMALL, R_LARGE = 1.0e-5, 2.0e-5
RHO_E = 1.0e-20                          # the initial content of the domain
RHO_M3 = 2000.0
DX3 = 0.05
T_END3 = 0.05
TOL_N = 1.0e-12

# --- L6: the 401 inlet of several families -----------------------------------------
RHO_G6 = 1.2                             # the uniform gas, at U_IN and T_IN
RHO_C6 = 1.0e-4                          # family i starts with RHO_C6 krho_i, above rho_empty
KRHO6 = (0.2, 0.1)                       # family 1, family 2
TOL_C6 = 1.0e-3
G6 = RHO_G6 * U_IN                       # L6g: the cell's G, the gas mass flux rho_g U
REFUSE6 = 'field 1, krho/(1 - krho_tot), is negative'
REFUSE6G = 'a 401 line without its 10th field G'

# --- L2: evaporation, case F's material and gas -------------------------------------
TOL_K = 1.0e-6


def as_written(x):
    """A value as the %.15E of the IC file gives it back."""
    return float('%.15E' % x)


def as_output(x):
    """An IC value as the solution file gives it back: printed to 17 significant digits, the value itself."""
    return as_written(x)


def vector(*values):
    """A value of input.ini per material; a string ('-') as it is."""
    return ' '.join(v if isinstance(v, str) else '%r' % v for v in values)


# ---------------------------------------------------------------------------
#  L1 - heating, each family on its own material
# ---------------------------------------------------------------------------

def heating(rep, label, phase, zones, fam_mat):
    """Families at rest heating in a gas at rest; family p is material fam_mat[p]."""
    case = Case(WORK / label.lower(), nx=8, Lx=1.0)
    written = case.properties_zones(250, 450, zones)
    rho_p = as_written(ALPHA1 * RHO_REF1)
    n = as_written(rho_p / (RHO_REF1 * 4.0 / 3.0 * math.pi * (0.5 * DP1) ** 3))
    taus = []
    for z in written:
        cp, rho_m = z['cp'][0], z['rho'][0]
        Rp = (0.75 * rho_p / (n * math.pi * rho_m)) ** (1.0 / 3.0)
        taus.append(rho_p * cp / (4.0 * math.pi * K1 * Rp * n))
    t_end, dt_max = taus[0], min(taus) / 1000.0
    case.families(*[(rho_p, 0.0, 0.0, 0.0, TP1, n)] * len(fam_mat))
    case.gas(rho=RHO_G1, u=0.0, v=0.0, w=0.0, T=TG1, R=R1, gam=GAM1, k=K1, mu=MU1)
    case.boundaries('extrapolation')
    case.phase(*phase)
    case.ini(t_end=t_end, drag='NoDrag', heat='Stokes', dt_max=dt_max,
             closures=('MK',) * len(fam_mat))
    print('   %-3s phase %s, tau = %s s' % (label, ' / '.join(phase), ', '.join('%.6e' % t for t in taus)))

    sol = try_run(rep, case.run)
    if sol is None:
        return
    t = sol['time']
    for p, m in enumerate(fam_mat):
        temp = sol['var'][p * NV + T]
        ref = TG1 + (TP1 - TG1) * math.exp(-t / taus[m])
        err = max(abs(x - ref) for x in temp) / (TG1 - TP1)
        others = [TG1 + (TP1 - TG1) * math.exp(-t / tau) for q, tau in enumerate(taus) if q != m]
        miss = ', '.join('%.3e' % (abs(o - ref) / (TG1 - TP1)) for o in others) or '-'
        print('       family %d (material %s): T_p ICE %.9f K, oracle %.9f K, error %.2e of the gap '
              '(other material: %s)' % (p + 1, zones[m]['zone'], temp[0], ref, err, miss))
        rep.check(err <= TOL_T, '%s: family %d heats as material %s to %.1e of the gap'
                  % (label, p + 1, zones[m]['zone'], err))


# ---------------------------------------------------------------------------
#  L2 - per-material evaporation tokens (case F's material and gas)
# ---------------------------------------------------------------------------

def evaporating(label, phase, zones=None, model=None, boiling=None, keys=None):
    """Case F's frozen-temperature cloud, one family per material line of phase.

    zones: the table (one per material), or None for the INI constants of one material.
    model: [ICE-Physics] evaporation (one word, or one per material), or None to leave the key out.
    boiling: (key, values), the boiling temperature per material under that key, or None for case F's.
    keys: {key: values}, constants given one value per material in place of case F's; None leaves the key out.
    """
    case = Case(WORK / label.lower(), nx=8, Lx=1.0)
    nmat = len(phase)
    if zones is not None:
        case.properties_zones(250, 1000, zones)
    case.families(*[(F.RHO_P0, 0.0, 0.0, 0.0, F.TP0, F.NDENS)] * nmat)
    case.gas(rho=F.RHO_G, u=0.0, v=0.0, w=0.0, T=F.TG, R=F.RGAS, gam=F.GAM, k=F.KG, mu=F.MU)
    case.boundaries('extrapolation')
    case.phase(*phase)
    phys = dict((k, vector(*[v] * nmat)) for k, v in F.VAPOUR.items())
    if boiling is not None:
        del phys['boiling-temperature']
        phys[boiling[0]] = vector(*boiling[1])
    for key, values in (keys or {}).items():
        if values is None:
            del phys[key]
        else:
            phys[key] = vector(*values)
    if model is not None:
        phys['evaporation'] = model
    case.ini(t_end=0.04, cfl=0.8, rk='RK2', drag='Stokes', heat='Stokes', rho_al=F.RHO_L,
             cs=F.CS_FROZEN, dt_max=2.0e-5, physics=phys, closures=('MK',) * nmat)
    return case


def evap_legs(rep):
    K_ref = F.slope('CEM')

    def slope_check(label, sol, p):
        rho = sol['var'][p * NV + RHO]
        K_ice = (F.D0 ** 2 - F.diameter(rho[0]) ** 2) / sol['time']
        err = abs(K_ice - K_ref) / K_ref
        print('       family %d: K ICE %.8e, CEM oracle %.8e, rel. error %.2e'
              % (p + 1, K_ice, K_ref, err))
        rep.check(err <= TOL_K and max(rho) - min(rho) <= 1.0e-12 * F.RHO_P0,
                  '%s: family %d evaporates as CEM, d-squared slope to %.1e' % (label, p + 1, err))

    def still_check(label, sol, p):
        rho, n = sol['var'][p * NV + RHO], sol['var'][p * NV + N]
        rho0, n0 = as_output(F.RHO_P0), as_output(F.NDENS)
        print('       family %d: rho_p %.15e (IC %.15e), n %.15e' % (p + 1, rho[0], rho0, n[0]))
        rep.check(all(x == rho0 for x in rho) and all(x == n0 for x in n),
                  '%s: family %d does not evaporate (rho_p and n kept to the last bit)' % (label, p + 1))

    def log_check(label, case, texts):
        log = (case.dir / 'log').read_text()
        # a material's group of the setup ('Material <m> (<name>)', its evaporation on the next line)
        rep.check(all(s in log for s in texts), '%s: the setup reports %s' % (label, '; '.join(
            ' '.join(s.split()) for s in texts)))

    two = [dict(cp=F.CS_FROZEN, rho=F.RHO_L, zone='A'), dict(cp=2000.0, rho=2000.0, zone='B')]

    print('   L2  "A 1" / "B 1", evaporation = CEM none')
    case = evaporating('L2', ('A 1', 'B 1'), two, model='CEM none')
    sol = try_run(rep, case.run)
    if sol is not None:
        slope_check('L2', sol, 0)
        still_check('L2', sol, 1)
        log_check('L2', case, (' Material 1 (A)\n   Evaporation                    CEM', ' Material 2 (B)\n   Evaporation                    none'))

    print('   L2b evaporation = none CEM, the materials of the table swapped')
    case = evaporating('L2b', ('B 1', 'A 1'), two[::-1], model='none CEM')
    sol = try_run(rep, case.run)
    if sol is not None:
        still_check('L2b', sol, 0)
        slope_check('L2b', sol, 1)
        log_check('L2b', case, (' Material 1 (B)\n   Evaporation                    none', ' Material 2 (A)\n   Evaporation                    CEM'))

    print('   L2c one material, its constants on the line of the phase file')
    constants = ('latent-heat', 'vapour-molar-mass', 'boiling-temperature', 'lewis-number', 'alpha-e')
    line = 'A 1 ' + ' '.join('%s=%r' % (k, F.VAPOUR[k]) for k in constants)
    case = evaporating('L2c', (line,), model='CEM', keys=dict.fromkeys(constants))
    sol = try_run(rep, case.run)
    if sol is not None:
        slope_check('L2c', sol, 0)

    print('   L2e control: one material, every constant in input.ini')
    case_e = evaporating('L2e', ('A 1',), model='CEM')
    sol = try_run(rep, case_e.run)
    if sol is not None:
        slope_check('L2e', sol, 0)
        rep.check((case.dir / 'OUTPUT/field.tec').exists() and
                  (case.dir / 'OUTPUT/field.tec').read_bytes() ==
                  (case_e.dir / 'OUTPUT/field.tec').read_bytes(),
                  'L2e: the constants of the phase file (L2c) give the field.tec of input.ini byte for byte')

    # The line of A gives a wrong latent heat, which input.ini overrides; that of B the right one, which - leaves to it
    print('   L2i "A 1 latent-heat=1e6" / "B 1 latent-heat=%r", latent-heat = %r -' % (F.LV, F.LV))
    case = evaporating('L2i', ('A 1 latent-heat=1e6', 'B 1 latent-heat=%r' % F.LV),
                       [dict(cp=F.CS_FROZEN, rho=F.RHO_L, zone=z) for z in 'AB'], model='CEM',
                       keys={'latent-heat': (F.LV, '-')})
    sol = try_run(rep, case.run)
    if sol is not None:
        slope_check('L2i', sol, 0)
        slope_check('L2i', sol, 1)
        warned = (case.dir / 'log').read_text().count('the value of input.ini is used')
        rep.check(warned == 1, 'L2i: one warning, for the material both files give (found %d)' % warned)

    same = [dict(cp=F.CS_FROZEN, rho=F.RHO_L, zone='A'), dict(cp=F.CS_FROZEN, rho=F.RHO_L, zone='B')]
    tb = (F.TBOIL, F.TBOIL + 30.0)
    out = {}
    for label, key, values in (('L2f', 'boiling-temperature', tb), ('L2g', 'Tboil', tb),
                               ('L2h', 'boiling-temperature', tb[::-1])):
        print('   %s "A 1" / "B 1", evaporation = CEM, %s = %s' % (label, key, vector(*values)))
        case = evaporating(label, ('A 1', 'B 1'), same, model='CEM', boiling=(key, values))
        if try_run(rep, case.run) is not None:
            out[label] = (case.dir / 'OUTPUT/field.tec').read_bytes()
    if 'L2f' in out and 'L2g' in out:
        rep.check(out['L2g'] == out['L2f'], 'L2g: the alias Tboil gives L2f\'s field.tec byte for byte')
    if 'L2f' in out and 'L2h' in out:
        rep.check(out['L2h'] != out['L2f'], 'L2h: the two values swapped change field.tec, '
                  'so each reaches its own material')


def vapour_leg(rep):
    """L5: material A takes Lv, Mv, Cpv from its zone of the table, material B from the INI."""
    lv_a = 2.0e6
    zones = [dict(cp=F.CS_FROZEN, rho=F.RHO_L, psat=F.psat_cc, lv=lv_a, mv=F.MV, cpv=1900.0, zone='A'),
             dict(cp=F.CS_FROZEN, rho=F.RHO_L, psat=F.psat_cc, lv=0.0, mv=0.0, cpv=0.0, zone='B')]
    print('   L5  "A 1" / "B 1", evaporation = d2-law, A with Lv = %.2e J/kg in its zone, '
          'B with latent-heat = %.2e J/kg' % (lv_a, F.LV))
    case = evaporating('L5', ('A 1', 'B 1'), zones, model='d2-law',
                       keys={'latent-heat': ('-', F.LV), 'vapour-molar-mass': ('-', F.MV),
                             'vapour-specific-heat': ('-', 0.0)})
    sol = try_run(rep, case.run)
    if sol is None:
        return
    oracles = ((F.slope('d2-law', lv=lambda T: lv_a), 'its Lv column'), (F.slope('d2-law'), 'latent-heat'))
    for p, (K_ref, source) in enumerate(oracles):
        rho = sol['var'][p * NV + RHO]
        K_ice = (F.D0 ** 2 - F.diameter(rho[0]) ** 2) / sol['time']
        err = abs(K_ice - K_ref) / K_ref
        print('       family %d: K ICE %.8e, d2-law oracle with %s %.8e, rel. error %.2e'
              % (p + 1, K_ice, source, K_ref, err))
        rep.check(err <= TOL_K and max(rho) - min(rho) <= 1.0e-12 * F.RHO_P0,
                  'L5: family %d evaporates with %s, d-squared slope to %.1e' % (p + 1, source, err))


# ---------------------------------------------------------------------------
#  L3, L4 - inlet records per family, inlet density per material
# ---------------------------------------------------------------------------

def empty_state(nfam):
    """The initial content: 1e-20 kg/m^3 moving at the inlet speed, the same for every family."""
    n = RHO_E / (RHO_M3 * 4.0 / 3.0 * math.pi * R_SMALL ** 3)
    return [(RHO_E, U_IN, 0.0, 0.0, T_IN, n)] * nfam


def inlet_check(rep, label, sol, radii, rho_mats):
    """The filled cells of one mesh block: each family's n rho_mat 4/3 pi r^3 / rho_p = 1,
    and n_1/n_2 = (r_2/r_1)^3 rho_mat2/rho_mat1."""
    rho1 = sol['var'][RHO]
    filled = [c for c in range(len(rho1)) if rho1[c] >= 0.5 * RHO_IN]
    expect = (radii[1] / radii[0]) ** 3 * rho_mats[1] / rho_mats[0]
    ratio_err, own_err = 0.0, 0.0
    for c in filled:
        n1, n2 = sol['var'][N][c], sol['var'][NV + N][c]
        ratio_err = max(ratio_err, abs(n1 / n2 / expect - 1.0))
        for p in (0, 1):
            vol = 4.0 / 3.0 * math.pi * radii[p] ** 3
            own_err = max(own_err, abs(sol['var'][p * NV + N][c] * rho_mats[p] * vol
                                       / sol['var'][p * NV + RHO][c] - 1.0))
    seen = sol['var'][N][filled[0]] / sol['var'][NV + N][filled[0]] if filled else float('nan')
    print('       %2d cells filled of %d; n_1/n_2 = %.15g (expected %.15g); rel. errors: ratio %.2e, '
          'per family %.2e' % (len(filled), len(rho1), seen, expect, ratio_err, own_err))
    rep.check(len(filled) >= 3, '%s: the inlet fills %d cells' % (label, len(filled)))
    if filled:
        rep.check(ratio_err <= TOL_N, '%s: n_1/n_2 = %.6g to %.1e' % (label, expect, ratio_err))
        rep.check(own_err <= TOL_N, '%s: each family injects n = rho_p / (rho_mat 4/3 pi r^3) to %.1e'
                  % (label, own_err))


def inlet_case(rep, label, phase, inlets, radii, rho_mats, zones=None):
    """One mesh block, uncoupled, two families; inlets as Case.boundaries takes them."""
    case = Case(WORK / label.lower(), nx=int(round(1.0 / DX3)), Lx=1.0)
    if zones is not None:
        case.properties_zones(250, 450, zones)
    case.families(*empty_state(2))
    case.boundaries('extrapolation', inlets=inlets)
    case.phase(*phase)
    case.ini(t_end=T_END3, drag='NoDrag', heat='NoHeat', rho_al=RHO_M3,
             closures=('MK', 'MK'))
    print('   %-3s phase %s, %d record block(s), radii %s um, rho_mat %s' % (
        label, ' / '.join(phase), len(inlets), '/'.join('%g' % (r * 1e6) for r in radii),
        '/'.join('%g' % r for r in rho_mats)))
    sol = try_run(rep, case.run)
    if sol is not None:
        inlet_check(rep, label, sol, radii, rho_mats)


def two_blocks(rep, label, radii, atlas):
    """Two disjoint mesh blocks of 20 and 12 cells, each with its face-1 inlet; radii[b][p].
    atlas: one block of records per family inside each mesh block; otherwise one record per
    face, fanned out over the families (radii[b][0] then serves both)."""
    case = Case(WORK / label.lower(), nx=20, Lx=1.0)
    blocks = []
    rows = []
    names = ['%s%d' % (s, p) for p in (1, 2) for s in ('rp', 'up', 'vp', 'wp', 'Tp', 'np')]
    for b, (nx, y0) in enumerate(((20, 0.0), (12, 1.0)), 1):
        xn = linspace(0.0, nx * DX3, nx + 1)
        cells = [[v] * nx for state in empty_state(2) for v in state]
        blocks.append((xn, [y0, y0 + DX3], [0.0, DX3], cells, 'B%d-CD' % b))
        pays = radii[b - 1] if atlas else radii[b - 1][:1]
        rows += [r for rp in pays for r in bc_rows(nx, 1, 1, block=b, inlet=inlet_payload(GP, U_IN, T_IN, rp))]
    write_tec_blocks(case.dir / 'INPUT/ic.tec', names, blocks)
    (case.dir / 'INPUT/bc.txt').write_text('\n'.join(rows) + '\n')
    case.phase('A 2')
    case.ini(t_end=0.03, drag='NoDrag', heat='NoHeat', rho_al=RHO_M3, closures=('MK', 'MK'))
    print('   %-3s two mesh blocks, %s, radii %s um' % (
        label, 'ATLAS order' if atlas else 'one record per face',
        ' | '.join('/'.join('%g' % (r * 1e6) for r in rb) for rb in radii)))
    if try_run(rep, lambda: run_ice(case.dir) or True) is None:
        return
    for b in (0, 1):
        sol = read_solution(case.dir / 'OUTPUT/field.tec', zone=b)
        print('       mesh block %d:' % (b + 1))
        inlet_check(rep, '%s block %d' % (label, b + 1), sol, radii[b], (RHO_M3, RHO_M3))


# ---------------------------------------------------------------------------
#  L6 - the 401 inlet of several families: IGLOO's mixture rule, and its refusals
# ---------------------------------------------------------------------------

def content_state(rho):
    """A family's initial content: rho kg/m^3 at the inlet speed and temperature, radius 10 um."""
    return (rho, U_IN, 0.0, 0.0, T_IN, rho / (RHO_M3 * 4.0 / 3.0 * math.pi * R_SMALL ** 3))


def mixture_case(name, phase, krhos, contents, mixture=True, g=0.0, u_gas=U_IN):
    """One mesh block, uncoupled, in a uniform gas (speed u_gas); face-1 code-401 records, one block of records per
    family in ATLAS's order (one record per face for one family), kV = kT = 1, radius 10 um, G = g."""
    case = Case(WORK / name, nx=int(round(1.0 / DX3)), Lx=1.0)
    case.families(*[content_state(c) for c in contents])
    case.gas(rho=RHO_G6, u=u_gas, v=0.0, w=0.0, T=T_IN, R=287.05, gam=1.4, k=0.026, mu=1.8e-5)
    case.boundaries('extrapolation', inlets=[inlet_payload(k, 1.0, 1.0, R_SMALL) for k in krhos], code=401,
                    mixture=mixture, g=g)
    case.phase(*phase)
    case.ini(t_end=T_END3, drag='NoDrag', heat='NoHeat', rho_al=RHO_M3, closures=('MK',) * len(krhos))
    return case


def mixture_leg(rep, label, phase, krhos):
    """Cell 1 holds rho_p,i/rho_g = krho_i/(1 - sum krho); with two families, rho_p,1/rho_p,2 = krho_1/krho_2
    in every cell."""
    case = mixture_case(label.lower(), phase, krhos, [RHO_C6 * k for k in krhos])
    print('   %-3s phase %s, 401 records krho %s, kV = kT = 1, radius %g um' % (
        label, ' / '.join(phase), ' / '.join('%g' % k for k in krhos), R_SMALL * 1e6))
    sol = try_run(rep, case.run)
    if sol is None:
        return
    rest = 1.0 - sum(krhos)
    for p, k in enumerate(krhos):
        got = sol['var'][p * NV + RHO][0] / RHO_G6
        ref = k / rest
        err = abs(got / ref - 1.0)
        print('       family %d: cell 1 rho_p/rho_g %.9f, oracle krho/(1 - sum krho) %.9f, rel. error %.2e'
              % (p + 1, got, ref, err))
        rep.check(err <= TOL_C6, '%s: family %d enters at krho/(1 - sum krho) = %.6f of the gas density '
                  '(%.1e)' % (label, p + 1, ref, err))
    if len(krhos) < 2:
        return
    rho1, rho2 = sol['var'][RHO], sol['var'][NV + RHO]
    filled = [c for c in range(len(rho1)) if rho1[c] >= 0.5 * krhos[0] / rest * RHO_G6]
    expect = krhos[0] / krhos[1]
    ratio_err = max(abs(rho1[c] / rho2[c] / expect - 1.0) for c in range(len(rho1)))
    print('       %2d cells filled of %d; rho_p1/rho_p2 = %.15g in cell 1 (expected %.15g), largest rel. error '
          'over the cells %.2e' % (len(filled), len(rho1), rho1[0] / rho2[0], expect, ratio_err))
    rep.check(len(filled) >= 3, '%s: the inlet fills %d cells' % (label, len(filled)))
    rep.check(ratio_err <= TOL_N, '%s: rho_p1/rho_p2 = krho_1/krho_2 = %g in every cell to %.1e'
              % (label, expect, ratio_err))


def g_leg(rep, label, krho, g):
    """One family, field 1 krho/(1 - krho), the cell's G = g: cell 1 holds rho_p/rho_g = field 1 (1 + G/(rho_g U))."""
    case = mixture_case(label.lower(), ('A 1',), (krho,), [RHO_C6 * krho], g=g)
    print('   %-3s phase A 1, 401 record krho %g, G %g kg/(s m^2), kV = kT = 1' % (label, krho, g))
    sol = try_run(rep, case.run)
    if sol is None:
        return
    got = sol['var'][RHO][0] / RHO_G6
    ref = krho / (1.0 - krho) * (1.0 + g / (RHO_G6 * U_IN))
    err = abs(got / ref - 1.0)
    print('       cell 1 rho_p/rho_g %.9f, oracle field 1 (1 + G/(rho_g U)) %.9f, rel. error %.2e' % (got, ref, err))
    rep.check(err <= TOL_C6, '%s: the family enters at field 1 (1 + G/(rho_g U)) = %.6f of the gas density (%.1e)'
              % (label, ref, err))


def rest_leg(rep, label, krho, g):
    """L6g's record in a gas at rest: no normal speed, G not divided by it: the run of G = 0 to the byte."""
    out = {}
    for name, gg in ((label.lower(), g), (label.lower() + '-g0', 0.0)):
        case = mixture_case(name, ('A 1',), (krho,), [RHO_C6 * krho], g=gg, u_gas=0.0)
        print('   %-3s phase A 1, 401 record krho %g, G %g kg/(s m^2), gas at rest' % (label, krho, gg))
        sol = try_run(rep, case.run)
        if sol is None:
            return
        rho = sol['var'][RHO]
        out[gg] = ((case.dir / 'OUTPUT/field.tec').read_bytes(), all(math.isfinite(x) for x in rho))
        print('       every density finite: %s; cell 1 %.3e kg/m^3' % (out[gg][1], rho[0]))
    rep.check(out[g][1] and out[g][0] == out[0.0][0], '%s: a gas at rest: G left out, every density finite and the '
              'field.tec of G = 0 byte for byte' % label)


def refusal_leg(rep, label, name, krhos, why, expect=REFUSE6, mixture=True):
    """A 401 record ICE cannot take stops the setup, naming the line and the field."""
    case = mixture_case(name, ('A 2',), krhos, [RHO_E] * len(krhos), mixture=mixture)
    print('   %-3s phase A 2, 401 records krho %s: %s' % (label, ' / '.join('%g' % k for k in krhos), why))
    try:
        run_ice(case.dir)
    except RuntimeError:
        text = '\n'.join((case.dir / f).read_text(errors='replace') for f in ('log', 'err')
                         if (case.dir / f).exists())
        where = [s.strip() for s in text.splitlines() if '[ICE::Setup_BC]' in s]
        print('       %s' % (where[0] if where else 'ICE stopped without a Setup_BC line'))
        rep.check(expect in text, '%s: %s is refused: %s' % (label, why, expect))
        return
    rep.check(False, '%s: %s ran to the end (exit 0); expected: %s' % (label, why, expect))


def main():
    rep = Report('L. Several materials')

    heating(rep, 'L1', ('A 1', 'B 1'), [MAT_A, MAT_B], [0, 1])
    heating(rep, 'L1b', ('A 2', 'B 1'), [MAT_A, MAT_B], [0, 0, 1])
    heating(rep, 'L1c', ('A 2',), [MAT_A], [0, 0])

    evap_legs(rep)
    vapour_leg(rep)

    pay = lambda r: inlet_payload(GP, U_IN, T_IN, r)                          # noqa: E731
    inlet_case(rep, 'L3', ('A 2',), [pay(R_SMALL), pay(R_LARGE)], (R_SMALL, R_LARGE), (RHO_M3, RHO_M3))
    inlet_case(rep, 'L3c', ('A 2',), [pay(R_SMALL), pay(R_SMALL)], (R_SMALL, R_SMALL), (RHO_M3, RHO_M3))
    two_blocks(rep, 'L3b', ((R_SMALL, R_LARGE), (R_LARGE, R_SMALL)), atlas=True)
    two_blocks(rep, 'L3d', ((R_SMALL, R_SMALL), (R_LARGE, R_LARGE)), atlas=False)

    inlet_case(rep, 'L4', ('A 1', 'B 1'), [pay(R_SMALL)], (R_SMALL, R_SMALL), (2000.0, 1000.0),
               zones=[dict(cp=1000.0, rho=2000.0, zone='A'), dict(cp=1000.0, rho=1000.0, zone='B')])
    inlet_case(rep, 'L4c', ('A 2',), [pay(R_SMALL)], (R_SMALL, R_SMALL), (2000.0, 2000.0),
               zones=[dict(cp=1000.0, rho=2000.0, zone='A')])

    mixture_leg(rep, 'L6', ('A 2',), KRHO6)
    mixture_leg(rep, 'L6c', ('A 1',), KRHO6[:1])
    refusal_leg(rep, 'L6r', 'l6r-sum', (0.6, 0.5), 'a krho sum of 1.1')
    refusal_leg(rep, 'L6r', 'l6r-negative', (0.2, -0.1), 'a negative krho')
    refusal_leg(rep, 'L6r', 'l6r-old', KRHO6, 'a file without G (an ATLAS before the mixture rule)',
                expect=REFUSE6G, mixture=False)
    g_leg(rep, 'L6g', KRHO6[0], G6)
    rest_leg(rep, 'L6z', KRHO6[0], G6)

    rep.close(WORK)


if __name__ == '__main__':
    main()
