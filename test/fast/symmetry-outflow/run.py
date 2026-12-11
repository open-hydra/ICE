"""Fast test: drops moving onto a symmetry face (300) stay in the domain; a dispersed-phase wall (301) lets them go.

The slab of NoExchange/MK (10 x 4 cells over 0.1 x 0.04 m, drops of rho = 1e-3 in a gas they do not feel: NoDrag,
NoHeat; RK3, MUSCL with van Leer, 20 steps of dt-max) with faces 3 and 4 given code 300 or 301 and the drops a uniform
v = +1e-3 m/s (towards face 4) or -1e-3 m/s (towards face 3); faces 1 and 2 extrapolation (400), u = 0. The drops'
mass is sum rho V over the cells (all of one volume), at the start and after the run:
  S+  300, v = +1e-3: kept to 1e-13 of itself. RED when a 300 face copies the cell for drops moving out through it:
      -5.0e-5, the flux rho v through face 4 over the run.
  S-  300, v = -1e-3: kept to 1e-13 (face 3 mirrors; measured 1.5e-15).
  W+  301, v = +1e-3: falls by the outflow through face 4, v t / Ly of itself (5.0e-5 at t = 2e-3 s), to 1e-13.
  W-  301, v = -1e-3: kept to 1e-13: face 3 mirrors a 301 face too.
ICE_BIN selects the binary; ICE_KEEP_WORK keeps work/ after a pass."""
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'verification'))
sys.path.insert(0, str(ROOT / 'NoExchange' / 'MK'))
from common import Report, run_ice  # noqa: E402
from make_case import slab, write_tec, write_bc, read_field  # noqa: E402

WORK = HERE / 'work'
CASE = ROOT / 'NoExchange' / 'MK'
NX, NY, LX, LY = 10, 4, 0.1, 0.04
RHO, RP, RHO_M, V = 1e-3, 1e-6, 2000.0, 1e-3
BOUND = 1e-13


def build(name, code, v):
    """the slab case with faces 3-4 = code and the drops at (0, v, 0)"""
    d = WORK / name
    if d.exists():
        shutil.rmtree(str(d))
    (d / 'INPUT').mkdir(parents=True)
    (d / 'MESH').mkdir()
    (d / 'OUTPUT').mkdir()
    shutil.copy(str(CASE / 'input.ini'), str(d / 'input.ini'))
    X, Y, Z = slab(nx=NX, ny=NY, Lx=LX, Ly=LY)
    shp = tuple(s - 1 for s in X.shape)
    one = np.ones(shp)
    n = RHO / (4.0 / 3.0 * np.pi * RP ** 3 * RHO_M)
    write_tec(str(d / 'INPUT/ic.tec'), ['x', 'y', 'z', 'rho', 'u', 'v', 'w', 'T', 'n'], X, Y, Z,
              [RHO * one, 0 * one, v * one, 0 * one, 300 * one, n * one])
    gas = [g * one for g in (1.0, 10.0, 0.0, 0.0, 400.0, 287.0, 1.4, 0.025, 2e-5, 0.0)]
    write_tec(str(d / 'INPUT/gas.tec'), ['x', 'y', 'z', 'rho', 'u', 'v', 'w', 'T', 'R', 'gamma', 'k', 'mu', 'dt'],
              X, Y, Z, gas)
    write_bc(str(d / 'INPUT/bc.txt'), shp[0], shp[1], shp[2], {1: 400, 2: 400, 3: code, 4: code, 5: 0, 6: 0})
    (d / 'INPUT/phase.txt').write_text('condensed-dispersed phase\nA 1\n')
    write_tec(str(d / 'MESH/mesh.tec'), ['x', 'y', 'z'], X, Y, Z, [])
    return d


def mass(path):
    """(sum of rho over the cells, the solution time) of a field file"""
    _, _, _, t, var = read_field(str(path))
    return float(np.sum(var[0])), t


def main():
    rep = Report('symmetry-outflow')
    WORK.mkdir(parents=True, exist_ok=True)
    for name, code, v in (('S+', 300, V), ('S-', 300, -V), ('W+', 301, V), ('W-', 301, -V)):
        d = build(name.replace('+', 'up').replace('-', 'dn'), code, v)
        m0, _ = mass(d / 'INPUT/ic.tec')
        try:
            run_ice(d)
        except RuntimeError as e:
            rep.check(False, '%s: %d faces 3-4, v = %+g: the run failed (%s)' % (name, code, v, e))
            continue
        m1, t = mass(d / 'OUTPUT/field.tec')
        change = m1 / m0 - 1.0
        if name == 'W+':
            expect = -V * t / LY
            rep.check(abs(change - expect) <= BOUND, '%s: 301 faces 3-4, v = %+g: the mass changes by %.4e of itself, the '
                      'outflow through face 4 v t / Ly = %.4e at t = %.6e s (difference %.1e, bound %.0e)'
                      % (name, v, change, expect, t, change - expect, BOUND))
        else:
            rep.check(abs(change) <= BOUND, '%s: %d faces 3-4, v = %+g: the mass changes by %.2e of itself over t = '
                      '%.6e s (bound %.0e)' % (name, code, v, change, t, BOUND))
    rep.close(WORK)


if __name__ == '__main__':
    main()
