"""
Helpers shared by the check scripts of the verification cases.

Standard library only. A check script reads the results of its runs, adds one
line per check with Checks.add() and ends with sys.exit(checks.report()): the
exit status is the number of failed checks, as for the unit tests.
"""

import math
import re


# * * * * * * * * * * * * * * Reading case files  * * * * * * * * * * * * * * #

def _text(path):
    with open(path) as f:
        # Comments removed, so that a commented entry is not read
        text = re.sub(r'/\*.*?\*/', ' ', f.read(), flags=re.S)
    return re.sub(r'//[^\n]*', ' ', text)


def read_scalar(path, keyword):
    """Value of a scalar entry 'keyword value;' that occurs once in the file."""
    m = re.findall(r'(?:^|[\s{;])' + re.escape(keyword) + r'\s+([^\s;]+)\s*;',
                   _text(path))
    if len(m) != 1:
        raise ValueError(f'{path}: {len(m)} entries {keyword}, expected one')
    return float(m[0])


def zone_text(path, zone):
    """Text of the dictionary 'zone { ... }' that occurs once in the file
    (a zone of a nuclearData with one state)."""
    text = _text(path)
    starts = [m.end() for m in
              re.finditer(r'(?:^|\s)' + re.escape(zone) + r'\s*\{', text)]
    if len(starts) != 1:
        raise ValueError(f'{path}: {len(starts)} dictionaries {zone}, '
                         'expected one')
    depth, i = 1, starts[0]
    while depth:
        depth += {'{': 1, '}': -1}.get(text[i], 0)
        i += 1
    return text[starts[0]:i - 1]


def read_group_list(path, keyword, zone=None):
    """List of an entry 'keyword nonuniform List<scalar> n (v1 ... vn);' that
    occurs once in the file, or in the dictionary of the zone if given (a
    nuclearData with one state)."""
    text = zone_text(path, zone) if zone else _text(path)
    m = re.findall(re.escape(keyword)
                   + r'\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(([^)]*)\)',
                   text)
    if len(m) != 1:
        raise ValueError(f'{path}: {len(m)} entries {keyword}, expected one')
    values = [float(x) for x in m[0][1].split()]
    if len(values) != int(m[0][0]):
        raise ValueError(f'{path}: {keyword} has {len(values)} values, '
                         f'header says {m[0][0]}')
    return values


def read_list(path, keyword):
    """List of an entry 'keyword ( v1 ... vn );' that occurs once in the
    file."""
    m = re.findall(r'(?:^|[\s{;])' + re.escape(keyword) + r'\s*\(([^()]*)\)\s*;',
                   _text(path))
    if len(m) != 1:
        raise ValueError(f'{path}: {len(m)} entries {keyword}, expected one')
    return [float(x) for x in m[0].split()]


def read_field(path):
    """Internal field of an ASCII volScalarField, volVectorField or
    volTensorField: a list of floats or of tuples (3 or 9 components, xx xy
    xz yx ... for a tensor). A uniform field is returned as one value."""
    text = _text(path)
    m = re.search(r'internalField\s+uniform\s+([^;]+);', text)
    if m:
        v = m.group(1).strip()
        return (tuple(float(x) for x in v.strip('()').split())
                if v.startswith('(') else float(v))
    m = re.search(r'internalField\s+nonuniform\s+List<(scalar|vector|tensor)>\s+'
                  r'(\d+)\s*\(', text)
    if not m:
        raise ValueError(f'{path}: no internalField')
    n = int(m.group(2))
    body = text[m.end():]
    if m.group(1) == 'scalar':
        values = [float(x) for x in body.split(')', 1)[0].split()[:n]]
    else:
        values = [tuple(float(x) for x in t.split())
                  for t in re.findall(r'\(([^()]*)\)', body)[:n]]
    if len(values) != n:
        raise ValueError(f'{path}: {len(values)} values, header says {n}')
    return values


def read_patch(path, patch):
    """Face values (entry value) of a patch of an ASCII volScalarField or
    volVectorField: a list of floats or of 3-tuples, one per face (one
    element if the value is uniform)."""
    text = _text(path)
    m = re.search(r'boundaryField\s*\{', text)
    if not m:
        raise ValueError(f'{path}: no boundaryField')
    m = re.search(r'(?:^|\s)"?' + re.escape(patch) + r'"?\s*\{([^{}]*)\}',
                  text[m.end():])
    if not m:
        raise ValueError(f'{path}: no patch {patch}')
    body = m.group(1)
    u = re.search(r'(?:^|[\s;])value\s+uniform\s+(\([^)]*\)|[^\s;]+)\s*;',
                  body)
    if u:
        x = u.group(1)
        return [tuple(float(c) for c in x.strip('()').split())
                if x.startswith('(') else float(x)]
    u = re.search(r'(?:^|[\s;])value\s+nonuniform\s+List<(scalar|vector)>'
                  r'\s+(\d+)\s*\(', body)
    if not u:
        raise ValueError(f'{path}: patch {patch} has no value')
    rest = body[u.end():]
    if u.group(1) == 'scalar':
        values = [float(x) for x in rest.split(')', 1)[0].split()]
    else:
        values = [tuple(float(c) for c in t.split())
                  for t in re.findall(r'\(([^()]*)\)', rest)]
    if len(values) != int(u.group(2)):
        raise ValueError(f'{path}: patch {patch} has {len(values)} values, '
                         f'header says {u.group(2)}')
    return values


def read_keff(case, time):
    """keff written in <case>/<time>/uniform/reactorState."""
    return read_scalar(f'{case}/{time}/uniform/reactorState', 'keff')


def keff_history(log):
    """Every 'keff_ = value' line of a solver log, in order."""
    with open(log) as f:
        return [float(m.group(1)) for m in
                re.finditer(r'^keff_ = (\S+)', f.read(), flags=re.M)]


# * * * * * * * * * * * * * * * Error analysis * * * * * * * * * * * * * * * #

def observed_order(e_coarse, e_fine, ratio=2.0):
    """Observed order of an error between two meshes refined by 'ratio'."""
    return math.log(abs(e_coarse/e_fine))/math.log(ratio)


def richardson(f_coarse, f_fine, order, ratio=2.0):
    """Richardson extrapolation with a known order."""
    return f_fine + (f_fine - f_coarse)/(ratio**order - 1.0)


def rms(values):
    return math.sqrt(sum(v*v for v in values)/len(values))


def shape_error(values, reference, weights):
    """Weighted RMS difference of two distributions, each divided by its
    weighted mean (weights: cell volumes)."""
    w = sum(weights)
    mv = sum(v*x for v, x in zip(values, weights))/w
    mr = sum(r*x for r, x in zip(reference, weights))/w
    return math.sqrt(sum(x*(v/mv - r/mr)**2
                         for v, r, x in zip(values, reference, weights))/w)


def bisect(f, a, b, tol=1e-15):
    """Root of f in [a, b], where f changes sign, by bisection."""
    fa = f(a)
    if fa*f(b) > 0:
        raise ValueError('bisect: f does not change sign in the interval')
    while b - a > tol*max(1.0, abs(a)):
        m = 0.5*(a + b)
        fm = f(m)
        if fa*fm <= 0:
            b = m
        else:
            a, fa = m, fm
    return 0.5*(a + b)


def read_matrix(path, keyword):
    """Matrix of an entry 'keyword n m ( ( a b ... ) ... );' that occurs once
    in the file, as a list of rows."""
    m = re.findall(re.escape(keyword) + r'\s+(\d+)\s+(\d+)\s*\(((?:\s*\([^)]*\))*)\s*\)',
                   _text(path))
    if len(m) != 1:
        raise ValueError(f'{path}: {len(m)} entries {keyword}, expected one')
    rows = [[float(x) for x in r.split()]
            for r in re.findall(r'\(([^()]*)\)', m[0][2])]
    if len(rows) != int(m[0][0]) or any(len(r) != int(m[0][1]) for r in rows):
        raise ValueError(f'{path}: {keyword} is not {m[0][0]} x {m[0][1]}')
    return rows


# * * * * * * * * * * * * * * Special functions  * * * * * * * * * * * * * * #

# First zero of the Bessel function J0
J0_FIRST_ZERO = 2.404825557695773


def bessel_j0(x):
    """Bessel function J0 by its power series (relative error below 1e-15
    for |x| <= 6)."""
    term, total, k = 1.0, 0.0, 0
    while abs(term) > 1e-18*max(1.0, abs(total)) or k < 3:
        total += term
        k += 1
        term *= -(x/2.0)**2/k**2
    return total


# * * * * * * * * * * * * * * * * * * Checks * * * * * * * * * * * * * * * * #

class Checks:
    """Lines 'quantity, value, reference, tolerance, pass' and the report."""

    def __init__(self, title):
        self.title = title
        self.rows = []

    def add(self, name, value, reference, tolerance, relative=False):
        """Passes when |value - reference| <= tolerance, relative to
        |reference| if relative is True."""
        diff = abs(value - reference)
        if relative:
            diff /= abs(reference)
        ok = diff <= tolerance
        self.rows.append((name, value, reference, tolerance, relative, ok))
        return ok

    def add_minimum(self, name, value, minimum):
        """Passes when value >= minimum (e.g. a count from a log)."""
        ok = value >= minimum
        self.rows.append((name, value, minimum, None, False, ok))
        return ok

    def report(self):
        w = max([48] + [len(r[0]) for r in self.rows])
        print(f'\n{self.title}\n')
        print(f'{"check":<{w}} {"value":>17} {"reference":>17} '
              f'{"tolerance":>11}  result')
        for name, value, reference, tolerance, relative, ok in self.rows:
            tol = ('minimum' if tolerance is None
                   else f'{tolerance:.1e}' + (' rel' if relative else ''))
            print(f'{name:<{w}} {value:>17.12g} {reference:>17.12g} {tol:>11}  '
                  + ('passed' if ok else 'FAILED'))
        failed = sum(1 for r in self.rows if not r[-1])
        print(f'\n{len(self.rows) - failed} passed, {failed} failed\n')
        return failed
