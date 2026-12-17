"""
Manual decompositions of the pipe-junction regression cases: writes
<case>/constant/fluid/cellDecomposition (a labelList, one processor per cell)
for decomposePar with method manual (dataFile "cellDecomposition").

Usage:
  python3 pipeDecomposition.py <case> zones <n> [<zone>:<processor> ...]
      cells of cellZone <zone> on <processor>; zones not listed that end in
      a number k (pipek) on processor k % n; other zones on processor 0
  python3 pipeDecomposition.py <case> isolate <patch>
      the cells next to <patch> on processor 1, all others on processor 0
"""

import re
import sys


def strip(text):
    text = re.sub(r'/\*.*?\*/', ' ', text, flags=re.S)
    return re.sub(r'//[^\n]*', ' ', text)


def body(text):
    """Text after the FoamFile header."""
    text = strip(text)
    i = text.index('FoamFile')
    return text[text.index('}', i) + 1:]


def label_list(text):
    m = re.search(r'(\d+)\s*\(([^)]*)\)', body(text))
    return [int(x) for x in m.group(2).split()]


case, mode = sys.argv[1], sys.argv[2]
mesh = case + '/constant/fluid/polyMesh'
nCells = max(label_list(open(mesh + '/owner').read())) + 1
proc = [0]*nCells

if mode == 'zones':
    n = int(sys.argv[3])
    given = dict(a.split(':') for a in sys.argv[4:])
    for m in re.finditer(r'(\w+)\s*\{[^{}]*?cellLabels\s+List<label>\s*\d+\s*\(([^)]*)\)',
                         body(open(mesh + '/cellZones').read()), re.S):
        zone = m.group(1)
        if zone in given:
            p = int(given[zone])
        else:
            k = re.search(r'(\d+)$', zone)
            p = int(k.group(1)) % n if k else 0
        for c in m.group(2).split():
            proc[int(c)] = p
elif mode == 'isolate':
    patch = sys.argv[3]
    b = body(open(mesh + '/boundary').read())
    m = re.search(re.escape(patch) + r'\s*\{([^}]*)\}', b)
    nFaces = int(re.search(r'nFaces\s+(\d+)', m.group(1)).group(1))
    start = int(re.search(r'startFace\s+(\d+)', m.group(1)).group(1))
    owner = label_list(open(mesh + '/owner').read())
    for f in range(start, start + nFaces):
        proc[owner[f]] = 1
else:
    sys.exit('unknown mode ' + mode)

with open(case + '/constant/fluid/cellDecomposition', 'w') as f:
    f.write('FoamFile { version 2.0; format ascii; class labelList; '
            'object cellDecomposition; }\n%d\n(\n' % nCells)
    f.write('\n'.join(str(p) for p in proc))
    f.write('\n)\n')
print('cells', nCells, 'per processor',
      [proc.count(p) for p in range(max(proc) + 1)])
