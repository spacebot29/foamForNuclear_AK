"""
Compares the fields U, p_rgh and T of region fluid (or the fields and the
region given with --fields and --region) at the latest time common to the
case folders: each folder after the first against the first, field by
field, max |a - b| over the cells relative to max |b| (for U the magnitude
of the difference relative to the largest magnitude). Prints one line per
comparison and exits with the number of comparisons above the tolerance.

Usage: python3 pipeCompare.py [--region <region>] [--fields <f1,f2,...>]
       <tolerance> <reference folder> <folder> ...
"""

import os
import re
import sys

args = sys.argv[1:]
region, fields = 'fluid', ['U', 'p_rgh', 'T']
while args and args[0].startswith('--'):
    if args[0] == '--region':
        region = args[1]
    elif args[0] == '--fields':
        fields = args[1].split(',')
    else:
        sys.exit(f'unknown option {args[0]}')
    args = args[2:]


def latest(folder):
    times = [d for d in os.listdir(folder)
             if re.fullmatch(r'[0-9.eE+-]+', d) and d != '0'
             and os.path.isdir(os.path.join(folder, d, region))]
    return max(times, key=float)


def internal(path):
    text = open(path).read()
    m = re.search(r'internalField\s+uniform\s+([^;]+);', text)
    if m:
        v = m.group(1).strip()
        return None, v
    m = re.search(r'internalField\s+nonuniform\s+List<(scalar|vector)>\s+(\d+)\s*\(', text)
    body = text[m.end():]
    n = int(m.group(2))
    if m.group(1) == 'scalar':
        return 'scalar', [float(x) for x in body.split(')', 1)[0].split()[:n]]
    return 'vector', [tuple(float(x) for x in t.split())
                      for t in re.findall(r'\(([^()]*)\)', body)[:n]]


tol = float(args[0])
ref = args[1]
failed = 0
for folder in args[2:]:
    t = latest(ref)
    if latest(folder) != t:
        print(f'{folder}: latest time {latest(folder)} against {t} of {ref}')
        failed += 1
        continue
    for field in fields:
        kr, a = internal(os.path.join(ref, t, region, field))
        kf, b = internal(os.path.join(folder, t, region, field))
        if kr is None or kf is None or len(a) != len(b):
            ok = (a == b)
            diff = 0.0 if ok else float('inf')
        elif kr == 'scalar':
            scale = max(abs(x) for x in a) or 1.0
            diff = max(abs(x - y) for x, y in zip(a, b))/scale
        else:
            scale = max(sum(c*c for c in x)**0.5 for x in a) or 1.0
            diff = max(sum((c - d)**2 for c, d in zip(x, y))**0.5
                       for x, y in zip(a, b))/scale
        ok = diff <= tol
        failed += not ok
        print(f'{"passed" if ok else "FAILED"}  {folder} against {ref}, '
              f'{field} at {t}: relative difference {diff:.2e} '
              f'(tolerance {tol:.0e})')
sys.exit(failed)
