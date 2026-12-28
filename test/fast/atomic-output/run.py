"""Fast test: an output takes the place of the previous file only when it is complete ([ICE-IO] atomic-output).

The case is a 1-D MK stream carrying a density wave, its solution written at the end of the run, and in a steady
run its diagnostic file (residuals) too. Each leg runs it in a directory of its own.

  unwritable  a first run writes OUTPUT/field.tec; the temporary name of the solution, OUTPUT/field.part.tec, is then
              made a directory, so that the next write fails, and a longer run goes to its end: exit 0, the warning
              ' [WARNING] OUTPUT/field.tec was not written (status N)' once, a residual row at its last iteration,
              and OUTPUT/field.tec still the first run's, byte for byte (time-accurate)
  unwritable-vtk  the same in vtk raw, OUTPUT/field.part.vtm a directory: OUTPUT/field.vtm and the block files it
              lists stay the first run's, and no other block file of the solution is left
  unwritable-diag  the same for the diagnostic file of a steady run, OUTPUT/residuals.part.tec a directory: the
              warning for OUTPUT/residuals.tec, the file kept, while the solution is written
  in-place    atomic-output = false in a steady run, the temporary names of the solution and of the diagnostic file
              directories: both are written in their place, without a warning, the same bytes as with true and with
              nosync (the content does not depend on the key); tecplot ascii and vtk raw
  leftovers   temporary files that a killed run leaves (field.part.tec, field7.part.vtm, field-level2.part.tec,
              residuals.part.tec, field.tec.part) are gone once the set-up is over, other files stay (other.part.tec,
              fieldnotes.txt); temporary files put there during the run (field9.part.vtm, residuals-level3.part.tec)
              are gone at its normal end

A value of atomic-output other than true, nosync and false is refused at the set-up (fast/refusals).
"""
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'verification'))
from common import Case, ICE_BIN, GREEN, RED, RESET                    # noqa: E402

WORK = Path(__file__).resolve().parent / 'work'
VINJ, TINJ, RINJ, RHO_AL = 10.0, 300.0, 1.0e-5, 1000.0
MASS = RHO_AL * 4.0 / 3.0 * math.pi * RINJ**3
WARNING = ' [WARNING] OUTPUT/%s was not written (status '
LEFT = ['field.part.tec', 'field7.part.vtm', 'field-level2.part.tec', 'residuals.part.tec', 'field.tec.part']
KEPT = ['other.part.tec', 'fieldnotes.txt']
LEFT_DURING = ['field9.part.vtm', 'residuals-level3.part.tec']


def set_key(text, section, key, value):
    """text of an input.ini with key = value in [section]: the line of the key replaced, or added after the header."""
    lines, current, done = text.split('\n'), None, False
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith('['):
            current = s.strip('[]')
        elif current == section and s.split('=')[0].strip() == key:
            lines[i], done = '%s = %s' % (key, value), True
    if not done:
        k = lines.index('[%s]' % section)
        lines.insert(k + 1, '%s = %s' % (key, value))
    return '\n'.join(lines)


def build(work, iters, keys=None, steady=False):
    """The stream, iters iterations, a residual row at each one, the [ICE-IO] keys given."""
    case = Case(work, nx=100, Lx=0.32)
    rho = lambda x: 1.0 + 0.5 * math.sin(2.0 * math.pi * x / 0.32)                  # noqa: E731
    case.particles(rho, VINJ, 0.0, 0.0, TINJ, lambda x: rho(x) / MASS)
    case.boundaries(inlets=[{'gp': VINJ, 'v': VINJ, 'T': TINJ, 'r': RINJ}])
    case.ini(iters=iters, cfl=0.8, rk='RK2', drag='NoDrag', heat='NoHeat', rho_al=RHO_AL, dt_max=1.0,
             numerics={'time-accurate': not steady})
    configure(case.dir, iters, dict({'res-diter': 1}, **(keys or {})))
    return case.dir


def configure(d, iters, keys):
    """input.ini of d with iters iterations and the [ICE-IO] keys."""
    path = d / 'input.ini'
    text = set_key(path.read_text(), 'ICE-Parameters', 'iter-threshold', iters)
    for key, value in keys.items():
        text = set_key(text, 'ICE-IO', key, value)
    path.write_text(text)


def run(d):
    """Run ICE in d; (exit, log)."""
    env = dict(os.environ, OMP_NUM_THREADS='1', KMP_STACKSIZE='100M', OMP_STACKSIZE='100M')
    with open(str(d / 'log'), 'w') as out:
        rc = subprocess.call([str(ICE_BIN)], cwd=str(d), stdout=out, stderr=subprocess.STDOUT, env=env)
    return rc, (d / 'log').read_text(errors='replace')


def last_row(d):
    """The iteration of the last row of the residual history, 0 without one."""
    path = d / 'OUTPUT' / 'residual-history.dat'
    rows = [line.split()[0] for line in path.read_text().split('\n') if line.split() and line.split()[0].isdigit()] \
        if path.exists() else []
    return int(rows[-1]) if rows else 0


def files(d, stem=''):
    """{path under OUTPUT: bytes} of the output files whose names begin with stem, the history left out."""
    out = d / 'OUTPUT'
    return {str(p.relative_to(out)): p.read_bytes() for p in sorted(out.rglob('*'))
            if p.is_file() and p.name != 'residual-history.dat' and p.name.startswith(stem)}


def report(name, ok, detail):
    print('  %-15s %s  %s' % (name, (GREEN + 'PASS' + RESET) if ok else (RED + 'FAIL' + RESET), detail))
    return 0 if ok else 1


def unwritable(name, fmt, target, steady=False):
    """A first run, then the temporary name of the output target a directory and a longer run."""
    d = build(WORK / name, 20, {'sol-format': fmt}, steady)
    rc, log = run(d)
    if rc != 0 or not (d / 'OUTPUT' / target).exists():
        return report(name, False, 'the first run failed (exit %d) or wrote no %s' % (rc, target))
    stem, ext = os.path.splitext(target)
    before, others = files(d, stem), {f: b for f, b in files(d).items() if f not in files(d, stem)}
    (d / 'OUTPUT' / (stem + '.part' + ext)).mkdir()
    configure(d, 40, {})
    rc, log = run(d)
    warned, warnings = log.count(WARNING % target), log.count(' was not written (status ')
    after = files(d, stem)
    changed = sorted(set(before) ^ set(after)) + [f for f in before if f in after and before[f] != after[f]]
    # the other outputs are written: a run that wrote nothing would keep the target too
    written = all(f in files(d) and files(d)[f] != others[f] for f in others)
    ok = rc == 0 and warned == warnings == 1 and last_row(d) == 40 and not changed and written
    return report(name, ok, 'exit %d, last row %d, warning written %d time(s) (%d in all), %s, %d other file(s) %s' % (
        rc, last_row(d), warned, warnings, 'the %d file(s) of the first run kept, byte for byte' % len(before)
        if not changed else 'files CHANGED: %s' % changed, len(others), 'written again' if written else 'NOT written'))


def in_place(name, fmt, ext):
    """atomic-output = false in a steady run with the temporary names of the solution and of the diagnostic file
    directories; true and nosync give the same bytes."""
    got = {}
    for mode in ('false', 'true', 'nosync'):
        d = build(WORK / name / mode, 20, {'atomic-output': mode, 'sol-format': fmt}, steady=True)
        if mode == 'false':
            for stem in ('field', 'residuals'):
                (d / 'OUTPUT' / (stem + '.part' + ext)).mkdir()
        rc, log = run(d)
        got[mode] = (rc, log.count(' was not written (status '), files(d))
    rc, warned, data = got['false']
    complete = all(any(f == stem + ext for f in data) for stem in ('field', 'residuals'))
    same = complete and data == got['true'][2] == got['nosync'][2]
    ok = rc == 0 and warned == 0 and same and got['true'][0] == got['nosync'][0] == 0
    return report(name, ok, 'false: exit %d, %d warning(s), %d files %s; true and nosync exit %d and %d' % (
        rc, warned, len(data), 'with the bytes of true and nosync' if same else 'MISSING or DIFFERENT',
        got['true'][0], got['nosync'][0]))


def leftovers(name):
    """Temporary files before the run, gone after the set-up; others put there during it, gone at its end."""
    d = build(WORK / name, 20000)
    for f in LEFT + KEPT:
        (d / 'OUTPUT' / f).write_text('left\n')
    env = dict(os.environ, OMP_NUM_THREADS='1', KMP_STACKSIZE='100M', OMP_STACKSIZE='100M')
    start_left, end_left, planted = None, None, False
    with open(str(d / 'log'), 'w') as out:
        proc = subprocess.Popen([str(ICE_BIN)], cwd=str(d), stdout=out, stderr=subprocess.STDOUT, env=env)
        clock = time.time()
        while proc.poll() is None and time.time() - clock < 300:
            if last_row(d) > 0:
                start_left = [f for f in LEFT if (d / 'OUTPUT' / f).exists()]
                for f in LEFT_DURING:
                    (d / 'OUTPUT' / f).write_text('left\n')
                # put there while the run is still going: else the end could not be told from the set-up
                planted = proc.poll() is None
                break
            time.sleep(0.01)
        try:
            rc = proc.wait(timeout=300)
        except subprocess.TimeoutExpired:
            proc.kill()
            rc = proc.wait()
    if start_left is None or not planted:
        return report(name, False, 'exit %d, the run ended before the harness saw its set-up over: make it longer' % rc)
    end_left = [f for f in LEFT_DURING if (d / 'OUTPUT' / f).exists()]
    kept = [f for f in KEPT if (d / 'OUTPUT' / f).exists()]
    ok = rc == 0 and not start_left and not end_left and kept == KEPT
    return report(name, ok, 'exit %d; after the set-up %d of %d left over (%s), at the end %d of %d (%s); %d of %d '
                  'other files kept' % (rc, len(start_left), len(LEFT), ' '.join(start_left) or '-', len(end_left),
                                        len(LEFT_DURING), ' '.join(end_left) or '-', len(kept), len(KEPT)))


if __name__ == '__main__':
    print('an output replaces the previous file only when it is complete, [ICE-IO] atomic-output')
    if not ICE_BIN.exists():
        sys.exit('[fast] FAIL: no ICE binary at %s -- build first' % ICE_BIN)
    if WORK.exists():
        shutil.rmtree(str(WORK))
    fails = unwritable('unwritable', 'tecplot ascii', 'field.tec')
    fails += unwritable('unwritable-vtk', 'vtk raw', 'field.vtm')
    fails += unwritable('unwritable-diag', 'tecplot ascii', 'residuals.tec', steady=True)
    fails += in_place('in-place', 'tecplot ascii', '.tec')
    fails += in_place('in-place-vtk', 'vtk raw', '.vtm')
    fails += leftovers('leftovers')
    print('[fast] %s: atomic-output' % ('PASS' if fails == 0 else 'FAIL'))
    sys.exit(1 if fails else 0)
