"""
Mesh distortion and manufactured source of the case (called by Allrun from a
run folder).

Usage: python3 makeSource.py distort <amplitude>   (moves the points of
           constant/neutroRegion/polyMesh/points)
       python3 makeSource.py source <amplitude of the flux>   (writes
           0/neutroRegion/defaultExternalSourceFlux from 0/neutroRegion/C)

Distortion: x' = x + a L sin(2 pi x/L) sin(pi y/L),
            y' = y + a L sin(pi x/L) sin(2 pi y/L),
zero on the sides of the square, so that the domain is unchanged and the
interior cells become non-orthogonal.

Source: flux phi = Phi0 sin(pi x/L) sin(pi y/L), so that
S = (2 D (pi/L)^2 + sigmaRemoval - nuSigmaEff/keff) phi, with D, sigmaRemoval,
nuSigmaEff from constant/neutroRegion/nuclearData, keff from
0/uniform/reactorState and L from system/neutroRegion/blockMeshDict.
"""

import math
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '../../../../common'))
import verification as v  # noqa: E402

L = v.read_scalar('system/neutroRegion/blockMeshDict', 'L')

if sys.argv[1] == 'distort':
    a = float(sys.argv[2])
    path = 'constant/neutroRegion/polyMesh/points'
    text = open(path).read()
    m = re.search(r'\n(\d+)\n\(\n', text)
    start = m.end()
    end = text.index('\n)', start)
    out = []
    for line in text[start:end].split('\n'):
        x, y, z = (float(c) for c in line.strip('()').split())
        dx = a*L*math.sin(2*math.pi*x/L)*math.sin(math.pi*y/L)
        dy = a*L*math.sin(math.pi*x/L)*math.sin(2*math.pi*y/L)
        out.append(f'({x + dx:.17g} {y + dy:.17g} {z:.17g})')
    open(path, 'w').write(text[:start] + '\n'.join(out) + text[end:])

elif sys.argv[1] == 'source':
    Phi0 = float(sys.argv[2])
    nuclearData = 'constant/neutroRegion/nuclearData'
    D = v.read_group_list(nuclearData, 'D')[0]
    sigmaRemoval = v.read_group_list(nuclearData, 'sigmaRemoval')[0]
    nuSigmaEff = v.read_group_list(nuclearData, 'nuSigmaEff')[0]
    keff = v.read_scalar('0/uniform/reactorState', 'keff')
    c = 2*D*(math.pi/L)**2 + sigmaRemoval - nuSigmaEff/keff
    S = [c*Phi0*math.sin(math.pi*x/L)*math.sin(math.pi*y/L)
         for x, y, z in v.read_field('0/neutroRegion/C')]
    values = '\n'.join(f'{s:.17g}' for s in S)
    open('0/neutroRegion/defaultExternalSourceFlux', 'w').write(f'''FoamFile
{{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      defaultExternalSourceFlux;
}}

dimensions      [0 -3 -1 0 0 0 0];

internalField   nonuniform List<scalar> {len(S)}
(
{values}
);

boundaryField
{{
    "(top|bottom)"
    {{
        type            zeroGradient;
    }}
    frontAndBack
    {{
        type            empty;
    }}
}}
''')
