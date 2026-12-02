#!/usr/bin/env python3
"""A stored pair's case (a copy of test/Cut/<pair>, its INPUT/part-* files and input.ini) made a case of n families of
its family 1's closure: part-phase.txt `A n`, a [ICE-Family<p>] section per family, the family's variables of the
initial solution repeated for each family (its names with the family's number), and the BC file written as one copy
per family. Each EDIT p:rec:code gives record rec of family p's copy the code `code` (its own lines kept when the code
reads the same ones, dropped otherwise), as a BC file whose copies disagree.

Usage: families.py <case dir> <n> [p:rec:code ...]   (the Refusals rows)"""
import re
import sys
from pathlib import Path

# the lines a record holds after its own: one (the cell across, or an inlet's fields), or a line of two counts and
# that many donor lines
ONE = (101, 201, 401, 402, 403, 411, 413)
DONORS = (102, 105, 106)


def records(lines):
    """[(header fields, header line, extra lines)] of a BC file"""
    out, p = [], 0
    while p < len(lines):
        if not lines[p].strip():
            p += 1
            continue
        h = lines[p].split()
        p += 1
        code = int(h[5])
        n = 0
        if code in ONE:
            n = 1
        elif code in DONORS:
            n = 1 + sum(int(v) for v in lines[p].split())
        out.append((h, lines[p - 1], lines[p:p + n]))
        p += n
    return out


def write_bc(path, recs, n, edits):
    """the copies block by block, every copy of one block together (as ATLAS writes them)"""
    out = []
    blocks = []
    for h, _, _ in recs:
        if h[0] not in blocks:
            blocks.append(h[0])
    for b in blocks:
        for p in range(1, n + 1):
            for r, (h, line, extra) in enumerate(recs, start=1):
                if h[0] != b:
                    continue
                code = edits.get((p, r))
                if code is None:
                    out.append(line)
                    out.extend(extra)
                    continue
                old = int(h[5])
                keep = (code in ONE and old in ONE) or (code in DONORS and old in DONORS)
                out.append('%8s%8s%8s%8s%8s%8d' % (tuple(h[:5]) + (code,)))
                if keep:
                    out.extend(extra)
    path.write_text('\n'.join(out) + '\n')


def write_ic(path, n):
    """the family's cell-centred variables (those after x, y, z) repeated n times per zone, numbered 1 to n"""
    lines = path.read_text().split('\n')
    at = [k for k, l in enumerate(lines) if l.strip().upper().startswith('ZONE')] + [len(lines)]
    names = re.findall(r'"([^"]*)"', '\n'.join(lines[:at[0]]))
    fam = names[3:]
    allnames = names[:3] + [re.sub(r'1$', str(p), v) for p in range(1, n + 1) for v in fam]
    out = [' VARIABLES =' + ' '.join('"%s"' % v for v in allnames)]
    nv = len(fam)
    for z in range(len(at) - 1):
        header = lines[at[z]]
        I, J, K = (int(re.search(r'\b%s\s*=\s*(\d+)' % a, header).group(1)) for a in 'IJK')
        nn = I * J * K
        nc = (I - 1) * (J - 1) * max(1, K - 1)
        values = ' '.join(lines[at[z] + 1:at[z + 1]]).split()
        assert len(values) == 3 * nn + nv * nc, 'zone of %d values, not %d' % (len(values), 3 * nn + nv * nc)
        header = re.sub(r'\[4-\d+\]=CELLCENTERED', '[4-%d]=CELLCENTERED' % (3 + n * nv), header)
        out.append(header)
        out.extend(' ' + v for v in values[:3 * nn])
        for p in range(n):
            out.extend(' ' + v for v in values[3 * nn:])
    path.write_text('\n'.join(out) + '\n')


def main():
    d, n = Path(sys.argv[1]), int(sys.argv[2])
    edits = {}
    for e in sys.argv[3:]:
        p, r, c = (int(v) for v in e.split(':'))
        edits[(p, r)] = c
    (d / 'INPUT' / 'part-phase.txt').write_text('condensed-dispersed phase\nA %d\n' % n)
    ini = (d / 'input.ini').read_text()
    closure = re.search(r'\[ICE-Family1\]\s*\n\s*closure\s*=\s*(\S+)', ini).group(1)
    ini = ini.rstrip('\n') + '\n' + ''.join('\n[ICE-Family%d]\nclosure                = %s\n' % (p, closure)
                                            for p in range(2, n + 1))
    (d / 'input.ini').write_text(ini)
    write_ic(d / 'INPUT' / 'part-ic.tec', n)
    bc = d / 'INPUT' / 'part-bc.txt'
    write_bc(bc, records(bc.read_text().split('\n')), n, edits)


if __name__ == '__main__':
    main()
