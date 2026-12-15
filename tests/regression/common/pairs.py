"""
Serial against parallel runs, from the references of regression cases.

Usage: python3 pairs.py <pairs file>
Each line of the file, "<case> <log> <case> <log> [<pattern> [<tolerance>]]",
names two logs whose quantities (names "<log>: <quantity>[<index>]" in
<case>/reference) are compared: every quantity of the first log whose name
matches the regular expression <pattern> (default: all but the inner
iterations) must be in the second and agree within <tolerance> relative
(default 1e-6; 1e-10 absolute). Exit status 1 if any differs.
"""

import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import regression  # noqa: E402

pairsFile = sys.argv[1]
base = os.path.dirname(os.path.abspath(pairsFile))
failed = 0
for line in open(pairsFile):
    if not line.strip() or line.startswith('#'):
        continue
    fields = line.split()
    caseA, logA, caseB, logB = fields[:4]
    pattern = re.compile(fields[4]) if len(fields) > 4 else None
    tol = float(fields[5]) if len(fields) > 5 else 1e-6
    refA, _ = regression.read_reference(os.path.join(base, '..', caseA, 'reference'))
    refB, _ = regression.read_reference(os.path.join(base, '..', caseB, 'reference'))
    n = 0
    for name, a in sorted(refA.items()):
        if not name.startswith(logA + ': '):
            continue
        quantity = name[len(logA) + 2:]
        include = (pattern.search(quantity) if pattern
                   else not quantity.startswith('iterations['))
        if not include:
            continue
        other = logB + name[len(logA):]
        n += 1
        if other not in refB:
            print(f'MISSING {caseB}: {other}')
            failed += 1
            continue
        b = refB[other]
        ok = abs(a - b) <= tol*max(abs(a), abs(b)) + 1e-10
        failed += not ok
        print(f'{"passed" if ok else "FAILED"}  {caseA} {name} = {a!r}, '
              f'{caseB} {other} = {b!r}, relative difference '
              f'{(b - a)/max(abs(a), 1e-300):.2e}')
    if n == 0:
        print(f'FAILED  no quantity of {caseA} {logA}')
        failed += 1
print(f'{failed} differences')
sys.exit(1 if failed else 0)
