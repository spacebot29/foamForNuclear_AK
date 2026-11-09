#!/bin/env python3
"""crackPaths.py <case> <N>: write <case>/0/crackingStress with the cracking
stress of baseCase on N radial rows of cells, one cell wide, evenly spaced
and offset by half a spacing from the x axis, and ten times that value
elsewhere, so that exactly N radial cracks can form; on an extruded (3D)
mesh, in every layer of cells. Needs <case>/0/C (postProcess -func
writeCellCentres)."""
import re
import sys

import numpy as np

sigmaCr = 130e6
strongFactor = 10

case = sys.argv[1]
N = int(sys.argv[2])

text = open(case + '/0/C').read()
body = text[text.index('internalField'):text.index('boundaryField')]
C = np.array([[float(v) for v in r.split()]
              for r in re.findall(r'\(([^()]*)\)', body[body.index('(') + 1:])])
x, y = C[:, 0], C[:, 1]
r = np.hypot(x, y)
layers = np.unique(np.round(C[:, 2], 9))

# Mean cell size in the x-y plane
h = np.sqrt(np.pi*r.max()**2*len(layers)/len(C))

# Along each ray, in each layer, the cells closest to it, one per distance
# from the centre
weak = np.zeros(len(C), dtype=bool)
for z in layers:
    inLayer = np.abs(C[:, 2] - z) < 1e-9
    for k in range(N):
        theta = (k + 0.5)*2*np.pi/N
        along = x*np.cos(theta) + y*np.sin(theta)
        across = np.abs(-x*np.sin(theta) + y*np.cos(theta))
        near = np.where(inLayer & (along > 0) & (across < 0.5*h))[0]
        taken = []
        for i in near[np.argsort(across[near])]:
            if all(abs(along[i] - along[j]) > 0.5*h for j in taken):
                taken.append(i)
        weak[taken] = True

# Empty patches (2D) need an empty entry
boundary = open(case + '/constant/polyMesh/boundary').read()
empty = re.findall(r'\n\s*(\w+)\s*\{\s*type\s+empty;', boundary)

s = np.where(weak, sigmaCr, strongFactor*sigmaCr)

with open(case + '/0/crackingStress', 'w') as f:
    f.write('''FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      crackingStress;
}

dimensions      [1 -1 -2 0 0 0 0];

internalField   nonuniform List<scalar>
%d
(
%s
)
;

boundaryField
{
    ".*"
    {
        type            zeroGradient;
    }
%s}
''' % (len(C), '\n'.join('%.6g' % v for v in s),
       ''.join('    %s\n    {\n        type            empty;\n    }\n' % p
               for p in empty)))

print('%d radial rows, %d weak cells of %d' % (N, weak.sum(), len(C)))
