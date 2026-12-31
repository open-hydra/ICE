"""Fast test: a full disk, what is lost and when the run stops.

A solution that cannot be written is a warning and the run goes on; the third in a row stops it. A row of
residual-history.dat or of a probe file that cannot be written is lost with a warning, and the file keeps whole rows
only. The case is the 1-D stream of fast/atomic-output, whose helpers are used; the temporary name of the solution,
OUTPUT/field.part.tec, made a directory makes it unwritable. Each leg runs in a directory of its own.

  three       a run of 20 iterations with an output every 2, after a first one whose solution is written: it stops at
              iteration 6 with a non-zero exit, three warnings and the message; the solution of the first run stays
  two         outputs at 3 and 6 and the end at 8, none written: exit 0
  in-between  every third output of a vtk run is written (a mkdir put first on the PATH, which ICE calls before each vtk
              output, makes and removes the directory): exit 0
  rows        the size of the files limited, once the run has written its first rows, to 1000 bytes above them (an MPI
              library makes files of its own when it starts): exit 0; the residual history and the probe hold the first
              rows of a run without the limit, whole, with one warning each and the number of the rows lost
  driver      test/unit/rows_check.f90 (ICE_ROWS_BIN): the same rows when the space comes back, byte for byte
"""
import importlib.util
import os
import resource
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location('atomic_output', str(HERE.parent / 'atomic-output' / 'run.py'))
ao = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ao)

WORK = HERE / 'work'
FIELD = ' [WARNING] OUTPUT/field.%s was not written (status '
STOP = 'STOP: 3 solution outputs in a row were not written'
FAILED = []


def check(name, ok, detail):
    print('  [%s] %-11s %s' % ('PASS' if ok else 'FAIL', name, detail))
    if not ok:
        FAILED.append(name)


def three():
    d = ao.build(WORK / 'three', 2, {'sol-diter': 1000})
    rc0, _ = ao.run(d)
    field = d / 'OUTPUT' / 'field.tec'
    before = field.read_bytes()
    (d / 'OUTPUT' / 'field.part.tec').mkdir()
    ao.configure(d, 20, {'sol-diter': 2})
    rc, log = ao.run(d)
    n, last = log.count(FIELD % 'tec'), ao.last_row(d)
    check('three', rc0 == 0 and rc != 0 and n == 3 and last == 6 and STOP in log and field.read_bytes() == before,
          'exit %d, %d warnings, last iteration %d, message %s, solution kept %s'
          % (rc, n, last, STOP in log, field.read_bytes() == before))


def two():
    d = ao.build(WORK / 'two', 8, {'sol-diter': 3})
    (d / 'OUTPUT').mkdir(exist_ok=True)
    (d / 'OUTPUT' / 'field.part.tec').mkdir()
    rc, log = ao.run(d)
    n, last = log.count(FIELD % 'tec'), ao.last_row(d)
    check('two', rc == 0 and n == 3 and last == 8 and 'STOP:' not in log,
          'exit %d, %d warnings, last iteration %d' % (rc, n, last))


def in_between():
    d = ao.build(WORK / 'in-between', 12, {'sol-diter': 1, 'sol-format': 'vtk raw'})
    (d / 'OUTPUT').mkdir(exist_ok=True)
    shim = d / 'shim'
    shim.mkdir()
    real = shutil.which('mkdir')
    # one call an output of a time-accurate run: the solution
    (shim / 'mkdir').write_text('''#!/bin/sh
"%s" "$@" || exit $?
echo call >> "%s/calls"
n=$(wc -l < "%s/calls")
if [ $((n %% 3)) -eq 0 ]; then rmdir OUTPUT/field.part.vtm 2>/dev/null
else "%s" -p OUTPUT/field.part.vtm; fi
exit 0
''' % (real, shim, shim, real))
    (shim / 'mkdir').chmod(0o755)
    path = os.environ['PATH']
    os.environ['PATH'] = '%s:%s' % (shim, path)
    rc, log = ao.run(d)
    os.environ['PATH'] = path
    n, last, calls = log.count(FIELD % 'vtm'), ao.last_row(d), len((shim / 'calls').read_text().split())
    check('in-between', rc == 0 and n == 8 and last == 12 and calls == 12,
          'exit %d, %d of %d solutions not written, last iteration %d' % (rc, n, calls, last))


def run_limited(d, files):
    """Run ICE in d, held while the limit on the size of its files is set, once files have their first rows; (exit, log)."""
    def mask():
        # the signal of the limit would end the run
        signal.pthread_sigmask(signal.SIG_BLOCK, [signal.SIGXFSZ])

    def size(f):
        return f.stat().st_size if f.is_file() else 0

    env = dict(os.environ, OMP_NUM_THREADS='1', KMP_STACKSIZE='100M', OMP_STACKSIZE='100M')
    # the log goes through a pipe, which has no size limit
    p = subprocess.Popen([str(ao.ICE_BIN)], cwd=str(d), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env,
                         preexec_fn=mask)
    while not all(size(f) > 0 for f in files) and not (d / 'OUTPUT' / 'field.tec').is_file():
        if p.poll() is not None:
            return -1, 'the run ended before its first rows:\n' + p.communicate()[0].decode(errors='replace')[-600:]
        time.sleep(0.001)
    p.send_signal(signal.SIGSTOP)
    if not os.WIFSTOPPED(os.waitpid(p.pid, os.WUNTRACED)[1]):
        return -1, 'the run ended before the limit was set'
    resource.prlimit(p.pid, resource.RLIMIT_FSIZE,
                     (max(size(f) for f in files) + 1000, resource.getrlimit(resource.RLIMIT_FSIZE)[1]))
    p.send_signal(signal.SIGCONT)
    log = p.communicate()[0].decode(errors='replace')
    return p.returncode, log


def rows():
    dirs = {}
    for name in ('rows-whole', 'rows'):
        dirs[name] = d = ao.build(WORK / name, 400, {'sol-diter': 1000})
        with open(str(d / 'input.ini'), 'a') as f:
            f.write('\n[ICE-Probes]\nprobe1 = mid\n\n[mid]\nvariables = rho_p1 u_p1 v_p1 T_p1\nditer = 1\n'
                    'index-position = 1 50 1 1\n')
    rc0, _ = ao.run(dirs['rows-whole'])
    rc, log = run_limited(dirs['rows'], [dirs['rows'] / 'OUTPUT' / f for f in ('residual-history.dat', 'mid.txt')])
    (dirs['rows'] / 'log').write_text(log)
    for name in ('residual-history.dat', 'mid.txt'):
        a, b = ((dirs[k] / 'OUTPUT' / name) for k in ('rows-whole', 'rows'))
        a, b = (x.read_bytes() if x.is_file() else b'' for x in (a, b))
        whole = 0 < len(b) < len(a) and a.startswith(b) and b.endswith(b'\n')
        warned = log.count(' [WARNING] a row of OUTPUT/%s was not written (status ' % name)
        lost = log.count(' row(s) of OUTPUT/%s lost' % name)
        check('rows', rc0 == 0 and rc == 0 and whole and warned == 1 and lost == 1,
              '%s: exit %d/%d, %d of %d lines, whole rows %s, %d warning, %d number of rows lost'
              % (name, rc0, rc, b.count(b'\n'), a.count(b'\n'), whole, warned, lost))


def driver():
    exe = os.environ.get('ICE_ROWS_BIN', '')
    if not (exe and os.access(exe, os.X_OK)):
        check('driver', False, 'no driver (ICE_ROWS_BIN = %r)' % exe)
        return
    d = WORK / 'driver'
    (d / 'OUTPUT').mkdir(parents=True)
    p = subprocess.run([exe], cwd=str(d), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log = p.stdout.decode(errors='replace')
    (d / 'log').write_text(log)
    n = sum(line.startswith('PASS') for line in log.split('\n'))
    check('driver', p.returncode == 0 and n == 19, 'exit %d, %d of 19 checks' % (p.returncode, n))


def main():
    shutil.rmtree(str(WORK), ignore_errors=True)
    WORK.mkdir()
    for leg in (three, two, in_between, rows, driver):
        leg()
    print('FullDisk: %s' % ('FAILED: ' + ' '.join(FAILED) if FAILED else 'PASS'))
    return 1 if FAILED else 0


if __name__ == '__main__':
    sys.exit(main())
