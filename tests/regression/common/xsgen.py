#!/usr/bin/env python3
"""Input generators of the regression cases with other cross-section inputs, meshes and
control-rod motion (called by the setup of those cases).

All inputs derive from the reflected slab of guidedCases/2_reactorSlabReflected_1D_1Gr_
neutronicDiffusion (1 group, 6 precursor groups, core 151 cells and reflector 2 x 150 cells,
z from -1.0985 to 1.0985 m).

  xsgen.py nd <out> <json spec>      nuclearData
  xsgen.py mesh <out> <json spec>    blockMeshDict of a stack of blocks
  xsgen.py crmove <out> <json spec>  CRmove
  xsgen.py field <out> <name> <dims> <value>   uniform volScalarField (patches walls, top|bottom)

nd spec: {"vars": [["TFuel", "lin"], ...], "moments": 1,
          "zones": {"core": {...}, "reflector": {...}, ...}   (reference zone data,
                                                               keys as in BASE below),
          "states": [{"name": "reference", "values": {"TFuel": 900}, "zones": ["core", ...]},
                     {"name": "s1", "values": {...}, "zones": {"core": {"nuSigmaEff": 5.6}}}]}
  A perturbed state takes the reference data of each zone it lists, with the overrides given.
mesh spec: {"axis": "z"|"x", "blocks": [[zone or null, z0, z1, n], ...]}
  axis x: the z stack rotated by +90 degrees about y, (x, y, z) -> (z, y, -x).
"""
import json
import sys

HEAD = """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      %s;
}
"""

LAMBDA = [0.0125371, 0.0300828, 0.109879, 0.325484, 1.3036, 9.51817]
BETA = [7.2315e-05, 0.000609661, 0.000471181, 0.00118907, 0.000445487, 9.58515e-05]

BASE = {
    'core': dict(fuelFraction=0.4, sigmaRemoval=5.0082, nuSigmaEff=5.5675, sigmaPow=1.0,
                 scat=0.1, discFactor=1.0, chiPrompt=1.0, chiDelayed=1.0, IV=7.1e-08,
                 D=0.1275, integralFlux=1.0, **{'lambda': LAMBDA}, Beta=BETA),
    'reflector': dict(fuelFraction=0.0, sigmaRemoval=3.0, nuSigmaEff=0.0, sigmaPow=0.0,
                      scat=0.1, discFactor=1.0, chiPrompt=0.0, chiDelayed=0.0, IV=7.1e-08,
                      D=0.2, integralFlux=1.0, **{'lambda': LAMBDA}, Beta=BETA),
}
XSKEYS = ('D', 'nuSigmaEff', 'sigmaPow', 'sigmaRemoval', 'chiPrompt', 'chiDelayed')
REFONLY = ('fuelFraction', 'secondaryPowerVolumeFraction', 'fractionToSecondaryPower',
           'dfAdjust', 'IV', 'discFactor', 'integralFlux')


def lst(v):
    if isinstance(v, list):
        return 'nonuniform List<scalar> %d (%s)' % (len(v), ' '.join(repr(x) for x in v))
    return 'nonuniform List<scalar> 1 (%r)' % v


def zone_text(name, d, moments, reference):
    out = ['            %s' % name, '            {']
    if reference:
        for k in REFONLY:
            if k in d:
                v = d[k]
                if k in ('IV', 'discFactor', 'integralFlux'):
                    out.append('                %-16s %s;' % (k, lst(v)))
                elif k == 'dfAdjust':
                    out.append('                %-16s %s;' % (k, 'true' if v else 'false'))
                else:
                    out.append('                %-16s %r;' % (k, v))
        out.append('                %-16s%s;' % ('lambda', lst(d['lambda'])))
        out.append('                %-16s%s;' % ('Beta', lst(d['Beta'])))
    for k in XSKEYS:
        out.append('                %-16s%s;' % (k, lst(d[k])))
    for m in range(moments):
        s = d['scat'] if m == 0 else d.get('scatP%d' % m, 0.0)
        out.append('                scatteringMatrixP%d 1 1 ( ( %r ) );' % (m, s))
    out.append('            }')
    return '\n'.join(out)


def nd(out, spec):
    zones = {k: dict(BASE.get(v.get('like', k), {}), **{kk: vv for kk, vv in v.items() if kk != 'like'})
             for k, v in spec['zones'].items()}
    moments = spec.get('moments', 1)
    s = [HEAD % 'nuclearData', 'energyGroups    1;', '', 'precGroups      6;', '']
    s.append('xsVariables\n{')
    for name, law in spec.get('vars', []):
        s.append('    %s %s;' % (name, law))
    s.append('}\n\nstates\n(')
    for st in spec['states']:
        s.append('    %s\n    {' % st['name'])
        for k, v in st.get('values', {}).items():
            s.append('        %s %r;' % (k, v))
        s.append('        zones\n        (')
        ref = st['name'] == 'reference'
        zl = st['zones']
        if isinstance(zl, list):
            zl = {z: {} for z in zl}
        for z, over in zl.items():
            d = dict(zones[z.split('@')[0]], **over)
            s.append(zone_text(z.split('@')[0], d, moments, ref))
        s.append('        );\n    }')
    s.append(');\n')
    open(out, 'w').write('\n'.join(s))


def mesh(out, spec):
    dx = dy = 0.1
    blocks = spec['blocks']
    zs = [blocks[0][1]] + [b[2] for b in blocks]
    rot = spec.get('axis', 'z') == 'x'
    verts = []
    for z in zs:
        for (x, y) in ((0, 0), (dx, 0), (dx, dy), (0, dy)):
            p = (z, y, -x) if rot else (x, y, z)
            verts.append('    (%r %r %r)' % p)
    s = [HEAD % 'blockMeshDict', 'scale 1;', 'vertices', '('] + verts + [');', 'blocks', '(']
    for k, (zone, z0, z1, n) in enumerate(blocks):
        v = ' '.join(str(4 * k + i) for i in range(8))
        s.append('    hex (%s) %s(1 1 %d) simpleGrading (1 1 1)' % (v, (zone + ' ') if zone else '', n))
    s += [');', 'edges ();', 'boundary', '(', '    walls', '    {', '        type patch;',
          '        faces', '        (']
    for k in range(len(blocks)):
        a = 4 * k
        for f in ((a, a + 1, a + 5, a + 4), (a + 1, a + 2, a + 6, a + 5),
                  (a + 2, a + 3, a + 7, a + 6), (a + 3, a, a + 4, a + 7)):
            s.append('            (%d %d %d %d)' % f)
    t = 4 * len(blocks)
    s += ['        );', '    }', '    bottom', '    {', '        type patch;',
          '        faces ((0 3 2 1));', '    }', '    top', '    {', '        type patch;',
          '        faces ((%d %d %d %d));' % (t, t + 1, t + 2, t + 3), '    }', ');', '']
    open(out, 'w').write('\n'.join(s))


def crmove(out, spec):
    s = [HEAD % 'CRmove', 'zones', '(']
    for name, d in spec.items():
        s.append('    %s' % name)
        s.append('    {')
        for k, v in d.items():
            s.append('        %s %s;' % (k, v))
        s.append('    }')
    s.append(');\n')
    open(out, 'w').write('\n'.join(s))


def field(out, name, dims, value):
    s = [HEAD.replace('dictionary', 'volScalarField') % name,
         'dimensions      %s;' % dims, '', 'internalField   uniform %s;' % value, '',
         'boundaryField', '{', '    walls', '    {', '        type zeroGradient;', '    }',
         '    "(top|bottom)"', '    {', '        type zeroGradient;', '    }', '}', '']
    open(out, 'w').write('\n'.join(s))


if __name__ == '__main__':
    what = sys.argv[1]
    if what == 'nd':
        nd(sys.argv[2], json.loads(sys.argv[3]))
    elif what == 'mesh':
        mesh(sys.argv[2], json.loads(sys.argv[3]))
    elif what == 'crmove':
        crmove(sys.argv[2], json.loads(sys.argv[3]))
    elif what == 'field':
        field(*sys.argv[2:6])
    else:
        sys.exit('unknown ' + what)
