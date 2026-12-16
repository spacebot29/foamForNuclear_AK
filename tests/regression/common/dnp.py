#!/usr/bin/env python3
"""Input of the regression case extSourceDNP: 2D_externalSourceDiffusion nuclearData with xsVariables TFuel lin, reference at
900 K (tutorial data) and a state s1 at 1200 K (D 0.13 0.05, scatteringMatrixP0 ((10 6) (1 10)));
field TFuel 1200 K in 0/neutroRegion. Usage: dnp.py <rootCase>"""
import re, sys
root = sys.argv[1]
p = root + '/constant/neutroRegion/nuclearData'
s = open(p).read()
s, n = re.subn(r'xsVariables[^{]*\{\}', 'xsVariables\n{\n    TFuel lin;\n}', s, count=1)
assert n == 1
i = s.index('reference'); j = s.index('{', i)
s = s[:j + 1] + '\n        TFuel 900;' + s[j + 1:]
# the reference zone text, copied into s1 with the changes
zi = s.index('zone0', j); zj = s.index('{', zi)
d = 0
for k in range(zj, len(s)):
    if s[k] == '{': d += 1
    elif s[k] == '}':
        d -= 1
        if d == 0: break
zone = s[zi:k + 1]
z1 = zone.replace('D               nonuniform List<scalar> 2(0.1 0.04);', 'D               nonuniform List<scalar> 2(0.13 0.05);')
z1 = z1.replace('scatteringMatrixP0 2 2 ( ( 10 5 ) ( 0 10 ) );', 'scatteringMatrixP0 2 2 ( ( 10 6 ) ( 1 10 ) );')
assert z1.count('0.13 0.05') == 1 and z1.count('( 10 6 )') == 1
# end of the reference state: the ')' closing its zones list, then '}'
e = s.index(');', k) ; e2 = s.index('}', e)
s = s[:e2 + 1] + '\n    s1\n    {\n        TFuel 1200;\n        zones\n        (\n            ' + z1 + '\n        );\n    }' + s[e2 + 1:]
open(p, 'w').write(s)
f = root + '/0/neutroRegion/TFuel'
open(f, 'w').write('''FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      TFuel;
}
dimensions      [0 0 0 1 0 0 0];
internalField   uniform 1200;
boundaryField
{
    walls
    {
        type zeroGradient;
    }
    "(front|back)"
    {
        type wedge;
    }
}
''')
