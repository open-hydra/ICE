"""Fast test: the inlet records with an acceleration length, 411 and 413: a 401 and a 403 whose field 2 is delta [m]
instead of kV. A 1-D duct, MK, one family, the inlet on face 1 in a gas moving along +x (one-way coupled), 400 on face 2:

  same       a 411 face whose delta no particle can cover (1e30 m: the speed ratio is 1) runs as a 401 face with kV = 1,
             every output file byte for byte, the log but for the lines of the acceleration length; 413 against 403
             likewise
  setup      a 411 run prints the line of the acceleration lengths at set-up
  at rest    a 411 face in a gas at rest takes the speed ratio 1 (the gas does not enter): one line, once
  refusals   field 2 of a 411 or 413 record zero, negative or not finite, a 411 without G, a 411 with drag = NoDrag: the
             setup stops, naming the field (or the drag law), the line and the record
"""
import filecmp
import math
import os
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'verification'))
from common import Case, Physics, GREEN, RED, RESET, ICE_BIN, mixture_401      # noqa: E402

WORK = Path(__file__).resolve().parent / 'work'
NX, LX = 16, 0.16
UG = 10.0
RINJ, RHO_AL, TINJ = 5.0e-6, 1000.0, 300.0
MASS = RHO_AL * 4.0 / 3.0 * math.pi * RINJ**3
RHO0 = 1.0e-3
KRHO, KT = 0.1, 1.0                          # 401: loading and temperature ratios
GP = 0.5                                     # 403: mass flux [kg/(s m^2)]


def p401(field2):
    """A 401 / 411 payload as ATLAS writes it (mixture rule, G last), field 2 as given"""
    return mixture_401(['%.10e %s normal normal %.10e %.10e 0.0 Dirac 0.0' % (KRHO, field2, KT, RINJ)])[0]


def p403(field2):
    """A 403 / 413 payload, field 2 as given"""
    return '%.16e %s normal normal %.16e %.16e 0.0 Dirac 0.0' % (GP, field2, TINJ, RINJ)


def write_bc(case, code, payload):
    """The duct's table: `code` with `payload` on face 1, 400 on faces 2 to 4, 0 on faces 5 and 6."""
    h = lambda i, j, k, f, c: '%8d%8d%8d%8d%8d%8d' % (1, i, j, k, f, c)          # noqa: E731
    rows = [h(1, 1, 1, 1, code), '   ' + payload, h(NX, 1, 1, 2, 400)]
    rows += [h(i, 1, 1, 3, 400) for i in range(1, NX + 1)] + [h(i, 1, 1, 4, 400) for i in range(1, NX + 1)]
    rows += [h(i, 1, 1, 5, 0) for i in range(1, NX + 1)] + [h(i, 1, 1, 6, 0) for i in range(1, NX + 1)]
    (case.dir / 'INPUT' / 'part-bc.txt').write_text('\n'.join(rows) + '\n')


def duct(name, code, payload, iters=200, drag='Stokes', ug=UG, reconstruction='MUSCL'):
    case = Case(WORK / name, nx=NX, Lx=LX)
    case.particles(RHO0, 0.0, 0.0, 0.0, TINJ, RHO0 / MASS)
    ph = Physics(ug=ug)
    case.gas(rho=ph.rho_g, u=ph.ug, v=0.0, w=0.0, T=ph.Tg, R=ph.R, gam=ph.gam, k=ph.kg, mu=ph.mu)
    write_bc(case, code, payload)
    case.ini(iters=iters, cfl=0.5, rk='RK2', drag=drag, heat='NoHeat', rho_al=RHO_AL, reconstruction=reconstruction)
    return case


def run(case):
    """The solver in the case folder: exit status and log."""
    out = subprocess.run([str(ICE_BIN)], cwd=str(case.dir), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         env=dict(os.environ, OMP_NUM_THREADS='1', KMP_STACKSIZE='100M'))
    text = out.stdout.decode('utf-8', 'replace')
    (case.dir / 'log').write_text(text)
    return out.returncode, text


def report(name, ok, detail):
    print('  %-24s %s  %s' % (name, (GREEN + 'PASS' + RESET) if ok else (RED + 'FAIL' + RESET), detail))
    return 0 if ok else 1


def timeless(text):
    """The log without the lines that carry a clock or a path, or that only a run with an acceleration length prints"""
    return [l for l in text.splitlines()
            if not re.search(r'[Tt]ime|elapsed|cycles|Date|date|/|acceleration length', l)]


def same(code, payload, code_d, payload_d):
    """The record code_d with payload_d against the record code with payload: the same outputs, byte for byte"""
    a, b = duct('same-%d' % code, code, payload), duct('same-%d' % code_d, code_d, payload_d)
    ra, ta = run(a)
    rb, tb = run(b)
    files = sorted(p.name for p in (a.dir / 'OUTPUT').iterdir())
    ok = ra == 0 and rb == 0 and len(files) > 0 and all(
        filecmp.cmp(str(a.dir / 'OUTPUT' / f), str(b.dir / 'OUTPUT' / f), shallow=False) for f in files)
    ok = ok and timeless(ta) == timeless(tb)
    return report('%d as %d' % (code_d, code), ok, 'exit %d/%d, %d output files and the log %s' % (
        ra, rb, len(files), 'identical' if ok else 'DIFFER'))


def refuse(name, code, payload, texts, drag='Stokes'):
    rc, text = run(duct(name, code, payload, iters=5, drag=drag))
    said = all(t in text for t in texts)
    return report(name, rc != 0 and said, 'exit %d, %s' % (rc, 'reported' if said else 'no message: %s' % texts))


def lines(name, code, payload, text, count, ug=UG):
    """The run succeeds and prints `text` on `count` lines"""
    rc, log = run(duct(name, code, payload, iters=20, ug=ug))
    n = sum(1 for l in log.splitlines() if text in l)
    return report(name, rc == 0 and n == count, 'exit %d, %d line(s) with %r (expected %d)' % (rc, n, text, count))


if __name__ == '__main__':
    print('The inlet records with an acceleration length, 411 and 413')
    far = '1.0000000000000000E+30'
    rc = same(401, p401(1.0), 411, p401(far))
    rc += same(403, p403(1.0), 413, p403(far))
    rc += lines('setup', 411, p401('1.0E-02'),
                '[ICE::Setup_BC] inlets with an acceleration length: 1 records 411 and 0 records 413, delta from', 1)
    rc += lines('at rest', 411, p401('1.0E-02'), 'the gas does not enter the domain at their face', 1, ug=0.0)
    rc += lines('entering', 411, p401('1.0E-02'), 'the gas does not enter the domain at their face', 0)
    rc += refuse('411, delta 0', 411, p401('0.0'),
                 ['line 2 (record 1, code 411): field 2, the acceleration length delta, is not positive'])
    rc += refuse('413, delta negative', 413, p403('-1.0E-02'),
                 ['line 2 (record 1, code 413): field 2, the acceleration length delta, is not positive'])
    rc += refuse('411, delta not finite', 411, p401('NaN'),
                 ['(record 1, code 411): field 2, the acceleration length delta, is not finite'])
    rc += refuse('411 without G', 411, ' '.join(p401('1.0E-02').split()[:9]),
                 ['(record 1, code 411): a 401 line without its 10th field G'])
    rc += refuse('411 with NoDrag', 411, p401('1.0E-02'),
                 ['line 2 (record 1, code 411): an acceleration length needs a drag law'], drag='NoDrag')
    sys.exit(1 if rc else 0)
