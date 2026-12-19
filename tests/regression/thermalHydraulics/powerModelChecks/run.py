"""
Checks of the power models of the structure that move results (run by
Allrun, with OpenFOAM and GeN-Foam in the environment), on the 1D_HX base of
negativeInputs (two channels of 60 cells joined by a heat exchanger, the
heater of 30 cells replaced by the model under test).

- First time step of lumpedNuclearStructure and nuclearFuelPin with 6 outer
  iterations: every cell of the heater starts from the same state, so that
  the node temperatures after the first step are the same in every cell
  (earlier versions integrated the first cell twice, 1.8 K hotter for the
  lumped structure). Tolerance 1e-10 relative.
- lumpedNuclearStructure at a fresh start: the fluid in the heater is not
  cooled by the first solve (earlier versions gave it a surface temperature
  of 0 K, 0.033 K of cooling here): the lowest fluid temperature of the
  heater after the first step is not below the initial one (1e-9 K).
- nuclearSteadyStatePebble at a restart: run to 0.02 s with a fixed step of
  0.0025 s, and restarted at 0.01 s, the pebble surface temperatures at
  0.02 s are equal within 1e-6 K (earlier versions started the restart from
  pebbleSurfaceTemperatureGuess: 3.4e-4 K).
Exit status: the number of failed checks.
"""

import os
import re
import shutil
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../negativeInputs'))
import run as N  # noqa: E402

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
    text = open(os.path.join(case, 'constant/fluidRegion/polyMesh/cellZones')
                ).read()
    m = re.search(r'heater\s*\{\s*type\s+cellZone\s*;\s*cellLabels\s+'
                  r'List<label>\s+\d+\s*\(([^)]*)\)', text)
    return [int(c) for c in m.group(1).split()]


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


def solve(case, log='log.GeN-Foam'):
    rc = N.sh('GeN-Foam', case, os.path.join(case, log))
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
    for name, change, fname in (
            ('lumped', N.lumped(), 'T.lumpedNuclearStructure'),
            ('pin', N.pin(), 'Trad.nuclearFuelPin')):
        case = prepare(f'first_{name}', change,
                       [('system/controlDict', 'endTime', DT),
                        ('system/controlDict', 'writeInterval', '1'),
                        (N.FV, 'PIMPLE.nOuterCorrectors', '6')])
        cells = heater_cells(case)
        if solve(case):
            results.append(False)
            continue
        lists = node_lists(os.path.join(case, DT, 'fluidRegion', fname))
        first = [lists[c][0] for c in cells]
        spread = (max(first) - min(first))/max(first)
        check(f'{name}: first node after the first step, spread over the '
              'heater', spread, 1e-10)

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

    # Pebble bed: continuous run against a restart at 0.01 s
    entries = [('system/controlDict', 'endTime', '0.02'),
               ('system/controlDict', 'writeInterval', '4')]
    cont = prepare('pebble_cont', N.pebble(), entries)
    rst = prepare('pebble_rst', N.pebble(), entries)
    ok = not solve(cont)
    N.dictionary(rst, [('system/controlDict', 'endTime', '0.01')])
    ok = ok and not solve(rst, 'log.GeN-Foam.1')
    N.dictionary(rst, [('system/controlDict', 'endTime', '0.02'),
                       ('system/controlDict', 'startFrom', 'latestTime')])
    ok = ok and not solve(rst, 'log.GeN-Foam.2')
    if not ok:
        results.append(False)
    else:
        f = 'fluidRegion/TpS.nuclearSteadyStatePebble'
        a = field(os.path.join(cont, '0.02', f))
        b = field(os.path.join(rst, '0.02', f))
        check('pebble: TpS at 0.02 s, continuous against restarted, K',
              max(abs(x - y) for x, y in zip(a, b)), 1e-6)

    failed = results.count(False)
    print(f'\n{len(results) - failed} passed, {failed} failed')
    return failed


if __name__ == '__main__':
    sys.exit(main())
