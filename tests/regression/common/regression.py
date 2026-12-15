"""
Quantities of a regression run and their comparison with stored values.

Usage: python3 regression.py check  <run folder> <reference file>
       python3 regression.py update <run folder> <reference file>

The quantities come from every solver log of the run (files log.GeN-Foam*,
in any subfolder): each series of values that a line of the logs repeats,
    keff_ = <value>                 (keff of the spatial solvers)
    power: <value>                  (power of the spatial solvers)
    Final neutroResidual at neutroIter no <n>: <r> - pow:<value>
                                    (power and inner iterations of each call
                                     of the spatial solvers)
    totalPower = <value> W          (point kinetics)
    totalReactivity = <value> pcm   (point kinetics)
    -> <term> = <value> pcm         (reactivity terms of point kinetics)
is stored at its last value and at a quarter, a half and three quarters of
its length, with the number of values (compared exactly). Names are
"<log path>: <quantity>[<index>]".

The reference file has one quantity per line, "<name> = <value>", and
optional lines "tolerance <relative> <absolute>" (default 1e-6 and 1e-10,
and 0.1 and 0 for the inner iterations:
|value - reference| <= relative max(|value|, |reference|) + absolute) and
"tolerance <relative> <absolute> <regular expression>" for the quantities
whose name matches the expression (the last matching line applies).
check prints the comparison and the number of differences (a quantity
missing on either side counts as one) and exits with 1 if there is any;
a quantity given twice in the reference is an error. update writes the
file, keeping its tolerance lines.
"""

import os
import re
import sys

PATTERNS = [
    ('keff', re.compile(r'^keff_ = (\S+)', re.M)),
    ('power', re.compile(r'^power: (\S+)', re.M)),
    ('totalPower', re.compile(r'totalPower\s*=\s*(\S+) W')),
    ('totalReactivity', re.compile(r'totalReactivity\s*=\s*(\S+) pcm')),
    ('pow', re.compile(r'Final neutroResidual at neutroIter no\s*\d+:\s*\S+ - pow:(\S+)')),
    ('iterations', re.compile(r'Final neutroResidual at neutroIter no\s*(\d+):')),
]
TERM = re.compile(r'^\s*-> (\w+)\s*=\s*(\S+) pcm', re.M)


def logs(run):
    for root, dirs, files in os.walk(run):
        dirs.sort()
        for f in sorted(files):
            if f.startswith('log.GeN-Foam'):
                yield os.path.join(root, f)


def quantities(run):
    values = {}
    for path in logs(run):
        text = open(path, errors='replace').read()
        name = os.path.relpath(path, run)
        series = [(q, [float(x) for x in p.findall(text)]) for q, p in PATTERNS]
        terms = {}
        for term, x in TERM.findall(text):
            terms.setdefault(term, []).append(float(x))
        series += sorted(terms.items())
        for q, s in series:
            if not s:
                continue
            values[f'{name}: {q}[n]'] = float(len(s))
            n = len(s)
            for i in sorted({n//4, n//2, (3*n)//4, n - 1}):
                values[f'{name}: {q}[{i}]'] = s[i]
    return values


def read_reference(path):
    ref, tols = {}, []
    for line in open(path):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        if line.startswith('tolerance'):
            parts = line.split(None, 3)
            tols.append((float(parts[1]), float(parts[2]),
                         re.compile(parts[3]) if len(parts) > 3 else None))
            continue
        name, value = line.rsplit(' = ', 1)
        if name in ref:
            raise SystemExit(f'{path}: quantity {name} given twice')
        ref[name] = float(value)
    return ref, tols


def tolerance(name, tols):
    # Inner-iteration counts within 10 % (a compiler or an MPI library can
    # move them by one); the number of values of a series exactly
    rel, abs_ = (0.1, 0.0) if ': iterations[' in name else (1e-6, 1e-10)
    for r, a, pattern in tols:
        if pattern is None or pattern.search(name):
            rel, abs_ = r, a
    if name.endswith('[n]'):
        return 0.0, 0.0
    return rel, abs_


def main():
    mode, run, refFile = sys.argv[1:4]
    values = quantities(run)
    if not values:
        print(f'no quantity found in the logs of {run}')
        return 1
    if mode == 'update':
        keep = []
        if os.path.exists(refFile):
            keep = [l for l in open(refFile) if l.startswith(('tolerance', '#'))]
        with open(refFile, 'w') as f:
            f.writelines(keep)
            for name, v in values.items():
                f.write(f'{name} = {v!r}\n')
        print(f'{refFile}: {len(values)} quantities written')
        return 0
    ref, tols = read_reference(refFile)
    failed = 0
    for name in sorted(set(ref) | set(values)):
        if name not in values or name not in ref:
            side = 'run' if name not in values else 'reference'
            print(f'MISSING in the {side}: {name}')
            failed += 1
            continue
        a, b = values[name], ref[name]
        rel, abs_ = tolerance(name, tols)
        ok = abs(a - b) <= rel*max(abs(a), abs(b)) + abs_
        if not ok:
            failed += 1
        diff = (a - b)/max(abs(b), 1e-300)
        print(f'{"passed" if ok else "FAILED"}  {name}: {a!r} '
              f'(reference {b!r}, relative difference {diff:.2e})')
    print(f'{len(ref)} quantities, {failed} differences')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
