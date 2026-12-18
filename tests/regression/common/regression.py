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

A case can add quantities in an optional file <case>/quantities, one per
line (lines starting with # are comments):
    field <folder> <time> <region> <field> [<field> ...]
        statistics of the cell values of each field (ASCII, as written by
        the solver) in <folder>/<time>/<region> of the run: average and
        integral weighted with the cell volumes, min and max; a vector or
        tensor field gives them for each component (<field>.x, .y, .z;
        <field>.xx, .xy, ...). <folder> is
        relative to the run folder (. for the run folder itself), <time> is
        a time folder or "latest" (the largest time written in <folder>),
        <region> the mesh region (. for none). The cell volumes are those of
        the field V of the same folder, written with postProcess -func
        writeCellVolumes when it is missing. Names are
        "<folder>/<time>/<region>/<field>: <statistic>", with the time
        folder found.
    series <name> <regular expression>
        a series of values of the logs, as the built-in ones above: the
        first group of each match of the expression in each log.GeN-Foam*.
The built-in series of the logs are taken in every case; field and series
lines are read only where the file exists.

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
import subprocess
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


def quantities(run, extra=()):
    values = {}
    for path in logs(run):
        text = open(path, errors='replace').read()
        name = os.path.relpath(path, run)
        series = [(q, [float(x) for x in p.findall(text)])
                  for q, p in PATTERNS + list(extra)]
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


# * * * * * * * * * * * Quantities of <case>/quantities * * * * * * * * * * #

def read_quantities(path):
    """Field lines (folder, time, region, fields) and series (name, pattern)
    of the file <case>/quantities, if it exists."""
    fields, series = [], []
    if not os.path.exists(path):
        return fields, series
    for line in open(path):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        kind, _, rest = line.partition(' ')
        if kind == 'field' and len(rest.split()) >= 4:
            folder, time, region, *names = rest.split()
            fields.append((folder, time, region, names))
        elif kind == 'series' and len(rest.split(None, 1)) == 2:
            name, pattern = rest.split(None, 1)
            series.append((name, re.compile(pattern, re.M)))
        else:
            raise SystemExit(f'{path}: cannot read the line: {line}')
    return fields, series


def latest_time(folder):
    if not os.path.isdir(folder):
        raise SystemExit(f'{folder}: no such folder')
    times = []
    for d in os.listdir(folder):
        try:
            times.append((float(d), d))
        except ValueError:
            pass
    if not times:
        raise SystemExit(f'{folder}: no time folder')
    return max(times)[1]


COMPONENTS = {'scalar': [''], 'vector': ['.x', '.y', '.z'],
              'symmTensor': ['.xx', '.xy', '.xz', '.yy', '.yz', '.zz'],
              'tensor': ['.xx', '.xy', '.xz', '.yx', '.yy', '.yz',
                         '.zx', '.zy', '.zz']}


def read_cell_values(path):
    """Cell values of a field written in ASCII: the names of the components
    ([''] for a scalar) and, for each component, the list of its cell
    values (one value for a uniform field)."""
    text = open(path, errors='replace').read()
    if re.search(r'^\s*format\s+binary\s*;', text, re.M):
        raise SystemExit(f'{path}: written in binary (writeFormat ascii needed)')
    m = re.search(r'^internalField\s+(uniform|nonuniform)\s+', text, re.M)
    if not m:
        raise SystemExit(f'{path}: no internalField')
    end = text.index(';', m.end())
    if m.group(1) == 'uniform':
        x = [float(t) for t in
             text[m.end():end].replace('(', ' ').replace(')', ' ').split()]
        names = [c for c in COMPONENTS.values() if len(c) == len(x)]
        if not names:
            raise SystemExit(f'{path}: uniform value of {len(x)} components')
        return names[0], [[v] for v in x]
    h = re.compile(r'List<(\w+)>\s*(\d+)\s*\(').match(text, m.end())
    if not h or h.group(1) not in COMPONENTS:
        raise SystemExit(f'{path}: not a scalar, vector or tensor field')
    names, n = COMPONENTS[h.group(1)], int(h.group(2))
    k = len(names)
    x = [float(t) for t in text[h.end():end].replace('(', ' ')
         .replace(')', ' ').split()[:k*n]]
    if len(x) != k*n:
        raise SystemExit(f'{path}: {len(x)} numbers for {n} values')
    return names, [x[i::k] for i in range(k)]


def field_statistics(run, fields):
    values = {}
    for folder, time, region, names in fields:
        case = os.path.normpath(os.path.join(run, folder))
        if time == 'latest':
            time = latest_time(case)
        where = os.path.join(case, time) if region == '.' \
            else os.path.join(case, time, region)
        vPath = os.path.join(where, 'V')
        if not os.path.exists(vPath):
            cmd = ['postProcess', '-func', 'writeCellVolumes', '-time', time]
            if region != '.':
                cmd += ['-region', region]
            with open(os.path.join(case, 'log.writeCellVolumes'), 'w') as log:
                subprocess.run(cmd, cwd=case, stdout=log,
                               stderr=subprocess.STDOUT)
            if not os.path.exists(vPath):
                raise SystemExit(f'{vPath}: not written, see '
                                 f'{os.path.join(case, "log.writeCellVolumes")}')
        _, (V,) = read_cell_values(vPath)
        prefix = os.path.normpath(os.path.join(folder, time, region))
        for name in names:
            path = os.path.join(where, name)
            components, cells = read_cell_values(path)
            for c, f in zip(components, cells):
                if len(f) == 1:
                    f = f*len(V)
                if len(f) != len(V):
                    raise SystemExit(f'{path}: {len(f)} values for '
                                     f'{len(V)} cells')
                integral = sum(a*b for a, b in zip(f, V))
                key = f'{prefix}/{name}{c}'
                values[f'{key}: average'] = integral/sum(V)
                values[f'{key}: integral'] = integral
                values[f'{key}: min'] = min(f)
                values[f'{key}: max'] = max(f)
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
    fields, series = read_quantities(
        os.path.join(os.path.dirname(os.path.abspath(refFile)), 'quantities'))
    values = quantities(run, series)
    values.update(field_statistics(run, fields))
    if not values:
        print(f'no quantity found in the logs or the fields of {run}')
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
