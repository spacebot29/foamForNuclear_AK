"""
Checks of the power models of the structure that move results (run by
Allrun, with OpenFOAM and GeN-Foam in the environment), on the 1D_HX base of
negativeInputs (two channels of 60 cells joined by a heat exchanger, the
heater of 30 cells replaced by the model under test).

- First time step of lumpedNuclearStructure, nuclearFuelPin and heatedPin
  with 6 outer iterations: every cell of the heater starts from the same
  state, so that the first node temperatures after the first step are the
  same in every cell within 1e-7 relative (the outer iterations leave a
  spread of about 2e-11 through the fluid temperature; earlier versions
  integrated the first cell of each processor twice: 2.7e-3, 1.2e-3 and
  1.1e-3). The same on 2 processors for lumpedNuclearStructure.
- lumpedNuclearStructure at a fresh start: the fluid in the heater is not
  cooled by the first solve (earlier versions gave it a surface temperature
  of 0 K, 0.033 K of cooling here): the lowest fluid temperature of the
  heater after the first step is not below the initial one (1e-9 K). At a
  restart from a time whose surface temperature is 0 K (written by earlier
  versions in a stage without the energy equation), it is replaced by the
  temperature of the last node: the fluid one step after the restart equals
  that of a restart whose surface temperature is that of the last node
  (1e-12 relative).
- nuclearSteadyStatePebble at a restart, with temperature-dependent
  conductivities and densities and one outer iteration: run to 0.0125 s
  with a fixed step of 0.0025 s, and restarted at 0.01 s, the pebble
  temperatures and densities at 0.0125 s are equal within 1e-6 K and 1e-9
  relative (earlier versions recomputed them from
  pebbleSurfaceTemperatureGuess: 0.09 K for the average fuel temperature).
Exit status: the number of failed checks.
"""

import importlib.util
import os
import re
import shutil
import sys

here = os.path.dirname(os.path.abspath(__file__))
# The case builders of negativeInputs (lumped, pin, pebble, prepare_hx),
# loaded by path under their own name
_spec = importlib.util.spec_from_file_location(
    'negativeInputs_run', os.path.join(here, '../negativeInputs/run.py'))
N = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(N)

run = os.path.join(here, 'run')
DT = '0.0025'


def field(path):
    """Internal field of a scalar or field-of-fields file (all values)."""
    text = open(path).read()
    m = re.search(r'internalField\s+uniform\s+([^;]*);', text)
    if m:
        return [float(m.group(1))]
    body = text[text.index('internalField'):]
    return [float(x) for x in re.findall(r'[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?',
                                         body.split('boundaryField')[0])[1:]]


def node_lists(path):
    """Lists of node temperatures per cell of a field of fields (entries
    n(v ...), n followed by a list on several lines, or n{v}); cells outside
    the zone have empty lists."""
    text = open(path).read()
    body = text[text.index('}') + 1:].split('boundaryField')[0]
    tokens = re.findall(r'[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?|[(){}]', body)
    pos = 0

    def take():
        nonlocal pos
        pos += 1
        return tokens[pos - 1]

    n = int(take())
    assert take() == '('
    lists = []
    for _ in range(n):
        k = int(take())
        bracket = take()
        if bracket == '{':
            value = float(take())
            assert take() == '}'
            lists.append([value]*k)
        else:
            lists.append([float(take()) for _ in range(k)])
            assert take() == ')'
    return lists


def heater_cells(case):
    """Cells of the zone heater (none on a processor without them)."""
    text = open(os.path.join(case, 'constant/fluidRegion/polyMesh/cellZones')
                ).read()
    m = re.search(r'heater\s*\{\s*type\s+cellZone\s*;\s*cellLabels\s+'
                  r'List<label>\s+(\d+)\s*\(([^)]*)\)', text)
    if m:
        return [int(c) for c in m.group(2).split()]
    m = re.search(r'heater\s*\{\s*type\s+cellZone\s*;\s*cellLabels\s+'
                  r'List<label>\s+(\d+)\s*\{(\d+)\}', text)
    if m:
        return [int(m.group(2))]*int(m.group(1))
    return []


def prepare(name, change, entries):
    case = os.path.join(run, name)
    shutil.copytree(os.path.join(run, 'base_hx'), case)
    change(case)
    N.dictionary(case, [('system/controlDict', 'adjustTimeStep', 'false'),
                        ('system/controlDict', 'deltaT', DT),
                        ('system/controlDict', 'writeControl', 'timeStep'),
                        ('system/controlDict', 'writePrecision', '17'),
                        ('system/controlDict', 'timePrecision', '10')]
                 + entries)
    return case


DECOMPOSE = ('FoamFile {{ version 2.0; format ascii; class dictionary; '
             'object decomposeParDict; }}\nnumberOfSubdomains {n};\n'
             'method scotch;\n')


def solve(case, log='log.GeN-Foam', nprocs=1):
    if nprocs == 1:
        rc = N.sh('GeN-Foam', case, os.path.join(case, log))
    else:
        for d in ('system', 'system/fluidRegion'):
            with open(os.path.join(case, d, 'decomposeParDict'), 'w') as f:
                f.write(DECOMPOSE.format(n=nprocs))
        rc = (N.sh('decomposePar -region fluidRegion -force', case,
                   os.path.join(case, 'log.decomposePar'))
              or N.sh(f'mpirun -np {nprocs} GeN-Foam -parallel', case,
                      os.path.join(case, log))
              or N.sh('reconstructPar -region fluidRegion', case,
                      os.path.join(case, 'log.reconstructPar')))
    if rc:
        print(f'{case}: GeN-Foam failed (exit {rc})')
    return rc


results = []


def check(name, value, tol):
    ok = value <= tol
    results.append(ok)
    print(f'{name:<64} {value:12.4g} <= {tol:.1e}  '
          + ('passed' if ok else 'FAILED'))


def main():
    shutil.rmtree(run, ignore_errors=True)
    os.makedirs(run)
    N.prepare_hx(os.path.join(run, 'base_hx'))

    # First time step with 6 outer iterations
    heated = N.phase(lambda t: re.sub(
        r'powerModel\s*\{\s*type\s+fixedPower;[^}]*\}',
        'powerModel\n        {\n            type heatedPin;\n'
        '            volumetricArea 300;\n            powerDensity 1.1e9;\n'
        '            T 653.15;\n            rho 7700;\n            Cp 500;\n'
        '            innerRadius 0;\n            outerRadius 0.0025;\n'
        '            k 20;\n            meshSize 6;\n        }', t, count=1))
    for name, change, fname, nprocs in (
            ('lumped', N.lumped(), 'T.lumpedNuclearStructure', 1),
            ('pin', N.pin(), 'Trad.nuclearFuelPin', 1),
            ('heatedPin', heated, 'Trad.heatedPin', 1),
            ('lumped', N.lumped(), 'T.lumpedNuclearStructure', 2)):
        case = prepare(f'first_{name}_np{nprocs}', change,
                       [('system/controlDict', 'endTime', DT),
                        ('system/controlDict', 'writeInterval', '1'),
                        (N.FV, 'PIMPLE.nOuterCorrectors', '6')])
        if solve(case, nprocs=nprocs):
            results.append(False)
            continue
        # The field of node temperatures is not reconstructed: read it on
        # each processor, with the heater cells of that processor
        dirs = ([case] if nprocs == 1 else
                [os.path.join(case, f'processor{p}') for p in range(nprocs)])
        first = []
        for d in dirs:
            lists = node_lists(os.path.join(d, DT, 'fluidRegion', fname))
            first += [lists[c][0] for c in heater_cells(d)]
        spread = (max(first) - min(first))/max(first)
        check(f'{name}, {nprocs} processor(s): first node after the first '
              'step, spread over the heater', spread, 1e-7)

    # Surface temperature of lumpedNuclearStructure at a fresh start
    case = prepare('lumped_start', N.lumped(),
                   [('system/controlDict', 'endTime', '0.005'),
                    ('system/controlDict', 'writeInterval', '1')])
    cells = heater_cells(case)
    T0 = min(field(os.path.join(case, '0/fluidRegion/T')))
    if solve(case):
        results.append(False)
    else:
        T = field(os.path.join(case, DT, 'fluidRegion/T'))
        T = T*len(cells) if len(T) == 1 else T
        check('lumped, fresh start: initial T - lowest heater T after the '
              'first step, K', T0 - min(T[c] for c in cells), 1e-9)
        # Restarts from 0.0025 s with the surface temperature of the heater
        # set to 0 K, and set to the temperature of the last node: the first
        # must replace 0 K by the second
        last = [l[-1] if l else 0.0 for l in node_lists(os.path.join(
            case, DT, 'fluidRegion/T.lumpedNuclearStructure'))]
        restarts = {}
        for name in ('zero', 'lastNode'):
            rcase = os.path.join(run, f'lumped_restart_{name}')
            shutil.copytree(case, rcase)
            shutil.rmtree(os.path.join(rcase, '0.005'))
            path = os.path.join(rcase, DT, 'fluidRegion',
                                'Tsurface.lumpedNuclearStructure')
            values = field(path)
            values = values*len(last) if len(values) == 1 else values
            for c in cells:
                values[c] = 0.0 if name == 'zero' else last[c]
            text = open(path).read()
            head, rest = text.split('internalField', 1)
            tail = rest[rest.index('boundaryField'):]
            body = '\n'.join(f'{x:.17g}' for x in values)
            open(path, 'w').write(
                head + f'internalField   nonuniform List<scalar> '
                f'{len(values)}\n(\n{body}\n)\n;\n\n' + tail)
            assert field(path) == values
            N.dictionary(rcase, [('system/controlDict', 'startFrom',
                                  'latestTime')])
            if solve(rcase):
                results.append(False)
            else:
                restarts[name] = field(os.path.join(rcase, '0.005',
                                                    'fluidRegion/T'))
        if len(restarts) == 2:
            a, b = restarts['zero'], restarts['lastNode']
            check('lumped, restart from a 0 K surface temperature against one '
                  'from the last node: fluid T, max rel.diff',
                  max(abs(x - y)/y for x, y in zip(a, b)), 1e-12)

    # Pebble bed with temperature-dependent conductivities and densities,
    # one outer iteration: continuous run against a restart at 0.01 s, at the
    # first time step after it
    def pebble_tdep(c):
        N.pebble()(c)
        N.edit(os.path.join(c, N.PP), lambda t: t
               .replace('pebbleGraphiteKCoeffs (41.68 0 0 0 0 0 0 0)',
                        'pebbleGraphiteKCoeffs (80 -0.04 0 0 0 0 0 0)')
               .replace('trisoFuelKCoeffs (3.3073 0 0 0 0 0 0 0)',
                        'trisoFuelKCoeffs (6 -0.003 0 0 0 0 0 0)')
               .replace('pebbleGraphiteDensityCoeffs (1700 0 0 0 0 0 0 0)',
                        'pebbleGraphiteDensityCoeffs (1800 -0.1 0 0 0 0 0 0)'))
    entries = [('system/controlDict', 'endTime', '0.0125'),
               ('system/controlDict', 'writeInterval', '1'),
               (N.FV, 'PIMPLE.nOuterCorrectors', '1')]
    cont = prepare('pebble_cont', pebble_tdep, entries)
    rst = prepare('pebble_rst', pebble_tdep, entries)
    ok = not solve(cont)
    N.dictionary(rst, [('system/controlDict', 'endTime', '0.01')])
    ok = ok and not solve(rst, 'log.GeN-Foam.1')
    N.dictionary(rst, [('system/controlDict', 'endTime', '0.0125'),
                       ('system/controlDict', 'startFrom', 'latestTime')])
    ok = ok and not solve(rst, 'log.GeN-Foam.2')
    if not ok:
        results.append(False)
    else:
        for name, tol, relative in (('TpS', 1e-6, False),
                                    ('Tfav', 1e-6, False),
                                    ('Tfmax', 1e-6, False),
                                    ('rhographite', 1e-9, True)):
            f = f'fluidRegion/{name}.nuclearSteadyStatePebble'
            a = field(os.path.join(cont, '0.0125', f))
            b = field(os.path.join(rst, '0.0125', f))
            a = a*len(b) if len(a) == 1 else a
            b = b*len(a) if len(b) == 1 else b
            # Cells outside the zone hold 0
            d = max(abs(x - y)/(abs(y) if relative and y else 1)
                    for x, y in zip(a, b))
            check(f'pebble: {name} at 0.0125 s, continuous against restarted'
                  + (', rel.' if relative else ', K'), d, tol)

    failed = results.count(False)
    print(f'\n{len(results) - failed} passed, {failed} failed')
    return failed


if __name__ == '__main__':
    sys.exit(main())
