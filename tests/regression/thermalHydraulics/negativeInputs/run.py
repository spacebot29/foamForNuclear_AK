"""
Negative tests of the single-phase thermal-hydraulics inputs (run by
Allrun, with OpenFOAM and GeN-Foam in the environment).

Each entry copies a base case, makes one edit and runs GeN-Foam; it passes
when the run stops (non-zero exit) with the expected message in its log, or,
for the entries without a message, when the run ends normally. Bases,
prepared once:
    hx    the tutorial featureCases/1D_HX/onePhase (two channels of 60 cells
          joined by a heat exchanger, onePhase), run to 0.02 s
    fsi   the solid region of featureCases/2D_HronTurekFSI3
          (extendedThermoMechanics) with the fluid region of 1D_HX renamed
          fluid, both under FSILoop with rhoPimpleFoam as the fluid solver
          (the mesh of 1D_HX in region fluid, which rhoPimpleFoam does not
          read before the check of the solver types); used only for the entry
          that selects onePhase as the fluid solver
Exit status: the number of failed entries.
"""

import os
import re
import shutil
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))
tutorials = os.path.normpath(os.path.join(here, '../../../../tutorials'))
hx = os.path.join(tutorials, 'featureCases/1D_HX/onePhase')
fsi = os.path.join(tutorials, 'featureCases/2D_HronTurekFSI3')
run = os.path.join(here, 'run')


def sh(cmd, cwd, log=None):
    with open(log or os.devnull, 'w') as out:
        return subprocess.run(cmd, cwd=cwd, shell=True, stdout=out,
                              stderr=subprocess.STDOUT, timeout=600).returncode


def dictionary(case, entries):
    for f, key, value in entries:
        if sh(f"foamDictionary -entry '{key}' -set '{value}' {f}", case):
            sys.exit(f'{case}: foamDictionary {f} {key} failed')


def edit(path, change):
    with open(path) as f:
        text = f.read()
    new = change(text)
    if new == text:
        raise RuntimeError(f'edit of {path} changed nothing')
    with open(path, 'w') as f:
        f.write(new)


def prepare_hx(case):
    for d in ('0', 'constant', 'system'):
        shutil.copytree(os.path.join(hx, d), os.path.join(case, d))
    dictionary(case, [('system/controlDict', 'endTime', '0.02'),
                      ('system/controlDict', 'writeInterval', '0.02')])
    sh('foamDictionary -entry functions -remove system/controlDict', case)


def prepare_fsi(case):
    for d in ('0', 'constant', 'system'):
        os.makedirs(os.path.join(case, d))
        shutil.copytree(os.path.join(fsi, d, 'solid'),
                        os.path.join(case, d, 'solid'))
        shutil.copytree(os.path.join(hx, d, 'fluidRegion'),
                        os.path.join(case, d, 'fluid'))
    for f in ('constant/regionProperties', 'system/regionsDict'):
        shutil.copy(os.path.join(fsi, f), os.path.join(case, f))
    shutil.copy(os.path.join(hx, 'system/controlDict'),
                os.path.join(case, 'system/controlDict'))
    dictionary(case, [('system/controlDict', 'endTime', '0.002'),
                      ('system/controlDict', 'adjustTimeStep', 'false'),
                      ('system/controlDict', 'removeBaffles', '{}')])
    sh('foamDictionary -entry functions -remove system/controlDict', case)


# * * * * * * * * * * * * * * * * Edits  * * * * * * * * * * * * * * * * * * #

PP = 'constant/fluidRegion/phaseProperties'
FV = 'system/fluidRegion/fvSolution'


def phase(change):
    return lambda case: edit(os.path.join(case, PP), change)


def regime_map(bounds):
    """A oneParameter regime map on the Reynolds number in regimeMapModels
    (empty in the tutorial)."""
    return phase(lambda t: re.sub(
        r'regimeMapModels\s*\{\s*\}',
        'regimeMapModels\n{\n    "lamTurb"\n    {\n        type oneParameter;\n'
        '        parameter "Re";\n        regimeBounds\n        {\n'
        + ''.join(f'            "{n}" ({a} {b});\n' for n, a, b in bounds)
        + '        }\n    }\n}', t, count=1))


def lumped(H='(1e7 1e7 1e7)', nodeClad=1, nodes=2, rhoCp='(3e6 3e6)',
           vf='(0.5 0.5)', qf='(1 0)', nodeMatrix=None, kappa=None,
           alpha=None, nodeFuel=0):
    """The fixedPower structure of 1D_HX replaced by a lumpedNuclearStructure
    of two nodes with the same power per unit cell volume."""
    block = ('powerModel\n        {\n'
             '            type            lumpedNuclearStructure;\n'
             '            volumetricArea  300;\n'
             '            cellPowerDensity 5.5e8;\n'
             f'            nodesNumber     {nodes};\n'
             f'            nodeFuel        {nodeFuel};\n'
             f'            nodeClad        {nodeClad};\n'
             + (f'            nodeMatrix      {nodeMatrix};\n'
                if nodeMatrix is not None else '')
             + (f'            kappaMatrix     {kappa};\n'
                if kappa is not None else '')
             + f'            heatConductances {H};\n'
             f'            rhoCp           {rhoCp};\n'
             f'            volumeFractions {vf};\n'
             f'            powerFractions  {qf};\n'
             '            T0              653.15;\n'
             + (f'            volumeFraction  {alpha};\n'
                if alpha is not None else '')
             + '        }')
    return phase(lambda t: re.sub(
        r'powerModel\s*\{\s*type\s+fixedPower;[^}]*\}', block, t,
        count=1))


def restarted(first, second):
    """Run first to 0.01 s, then apply second and restart to 0.02 s from the
    written time (a restart with other inputs)."""
    def change(case):
        first(case)
        dictionary(case, [('system/controlDict', 'endTime', '0.01'),
                          ('system/controlDict', 'writeInterval', '0.01')])
        sh('GeN-Foam', case, os.path.join(case, 'log.GeN-Foam.first'))
        second(case)
        dictionary(case, [('system/controlDict', 'endTime', '0.02'),
                          ('system/controlDict', 'startFrom', 'latestTime')])
    return change


def fixed_temperature(table):
    """The fixedPower structure of 1D_HX replaced by a fixedTemperature with
    this temperatureTimeProfile table."""
    block = ('powerModel\n        {\n'
             '            type            fixedTemperature;\n'
             '            volumetricArea  300;\n'
             '            T               653.15;\n'
             '            temperatureTimeProfile\n            {\n'
             '                type table; startTime 0;\n'
             f'                table table ({table});\n'
             '            }\n'
             '        }')
    return phase(lambda t: re.sub(
        r'powerModel\s*\{\s*type\s+fixedPower;[^}]*\}', block, t,
        count=1))


def pin(cladMeshSize=4, fuelMeshSize=16, gap='gapH 5000;'):
    """The fixedPower structure of 1D_HX replaced by a nuclearFuelPin (the
    pin of the verification case fuelPin)."""
    block = ('powerModel\n        {\n'
             '            type            nuclearFuelPin;\n'
             '            cellPowerDensity 5.5e8;\n'
             '            fuelInnerRadius 0;\n'
             '            fuelOuterRadius 0.0045;\n'
             '            cladInnerRadius 0.00465;\n'
             '            cladOuterRadius 0.00525;\n'
             f'            fuelMeshSize    {fuelMeshSize};\n'
             f'            cladMeshSize    {cladMeshSize};\n'
             '            fuelRho 10500; fuelCp 440; cladRho 7800; cladCp 565;\n'
             f'            fuelK 2; cladK 20.2; {gap}\n'
             '            fuelT 653.15; cladT 653.15;\n'
             '        }')
    return phase(lambda t: re.sub(
        r'powerModel\s*\{\s*type\s+fixedPower;[^}]*\}', block, t,
        count=1))


def heated(meshSize=6):
    """The fixedPower structure of 1D_HX replaced by a heatedPin (solid pin
    of radius 3 mm, power density per unit volume of the pin)."""
    block = ('powerModel\n        {\n'
             '            type            heatedPin;\n'
             '            innerRadius     0;\n'
             '            outerRadius     0.003;\n'
             f'            meshSize        {meshSize};\n'
             '            k 20; rho 7700; Cp 500;\n'
             '            powerDensity    7.5e8;\n'
             '            T               653.15;\n'
             '        }')
    return phase(lambda t: re.sub(
        r'powerModel\s*\{\s*type\s+fixedPower;[^}]*\}', block, t,
        count=1))


def pebble(nTRISO=9022):
    """The fixedPower structure of 1D_HX replaced by a
    nuclearSteadyStatePebble (the pebbles of the tutorial 3D_gFHR)."""
    block = ('powerModel\n        {\n'
             '            type            nuclearSteadyStatePebble;\n'
             '            cellPowerDensity 2e7;\n'
             '            pebbleSurfaceTemperatureGuess 900;\n'
             '            pebbleCoreRadius 1.38e-2;\n'
             '            pebbleMatrixRadius 1.8e-2;\n'
             '            pebbleShellRadius 2e-2;\n'
             '            trisoFuelRadius 212.5e-6;\n'
             '            trisoBufferRadius 312.5e-6;\n'
             '            trisoInnerPyCRadius 352.5e-6;\n'
             '            trisoSiCRadius 387.5e-6;\n'
             '            trisoOuterPyCRadius 427.5e-6;\n'
             f'            nTRISO          {nTRISO};\n'
             '            trisoFuelKCoeffs (3.3073 0 0 0 0 0 0 0);\n'
             '            trisoBufferKCoeffs (0.5 0 0 0 0 0 0 0);\n'
             '            trisoPyCKCoeffs (4 0 0 0 0 0 0 0);\n'
             '            trisoSiCKCoeffs (90.3 0 0 0 0 0 0 0);\n'
             '            pebbleGraphiteKCoeffs (41.68 0 0 0 0 0 0 0);\n'
             '            trisoFuelDensityCoeffs (11000 0 0 0 0 0 0 0);\n'
             '            trisoBufferDensityCoeffs (1000 0 0 0 0 0 0 0);\n'
             '            trisoPyCDensityCoeffs (1900 0 0 0 0 0 0 0);\n'
             '            trisoSiCDensityCoeffs (3200 0 0 0 0 0 0 0);\n'
             '            pebbleGraphiteDensityCoeffs (1700 0 0 0 0 0 0 0);\n'
             '            coolantDensityCoeffs (2413.03 -0.4884 0 0 0 0 0 0);\n'
             '        }')
    return phase(lambda t: re.sub(
        r'powerModel\s*\{\s*type\s+fixedPower;[^}]*\}', block, t,
        count=1))


entries = [
    # name, base, edit, expected message (None: the run must end normally)
    ('base 1D_HX runs', 'hx', None, None),
    ('nuclearFuelPin runs', 'hx', pin(), None),
    ('nuclearFuelPin: cladMeshSize 1', 'hx', pin(cladMeshSize=1),
     'fuelMeshSize and cladMeshSize of region heater are 16 and 1'),
    ('nuclearSteadyStatePebble runs', 'hx', pebble(), None),
    ('nuclearSteadyStatePebble: nTRISO 0', 'hx', pebble(nTRISO=0),
     'nTRISO of region heater is 0'),
    ('nuclearFuelPin: restart with other mesh sizes', 'hx',
     restarted(pin(), phase(lambda t: re.sub(r'fuelMeshSize\s+16;',
                                             'fuelMeshSize 20;', t))),
     'has 20 nodes in cell'),
    ('heatedPin runs', 'hx', heated(), None),
    ('heatedPin: meshSize 1', 'hx', heated(meshSize=1),
     'meshSize of region heater is 1'),
    ('heatedPin: restart with another meshSize', 'hx',
     restarted(heated(), phase(lambda t: re.sub(r'meshSize\s+6;',
                                                'meshSize 8;', t))),
     'has 6 nodes in cell'),
    ('nuclearSteadyStatePebble: zone without heat transfer', 'hx',
     lambda c: (pebble()(c), phase(lambda t: t.replace(
         '"heater:pHX:sHX"', '"pHX:sHX"'))(c)),
     'No heat transfer between the pebbles and the fluid'),
    ('lumpedNuclearStructure of two nodes runs', 'hx', lumped(), None),
    ('lumped: unused nodeMatrix (kappaMatrix 0) runs', 'hx',
     lumped(nodeMatrix=-1, kappa=0), None),
    ('lumped: heatConductances with 2 values', 'hx',
     lumped(H='(1e7 1e7)'),
     'heatConductances of region heater has 2 values: give 3'),
    ('lumped: rhoCp with 1 value', 'hx', lumped(rhoCp='(3e6)'),
     'rhoCp of region heater has 1 values: give 2'),
    ('lumped: powerFractions with 3 values', 'hx', lumped(qf='(1 0 0)'),
     'powerFractions of region heater has 3 values: give 2'),
    ('lumped: nodesNumber 0', 'hx', lumped(nodes=0),
     'nodesNumber of region heater is 0: give at least 1'),
    ('lumped: nodeClad beyond the last node', 'hx', lumped(nodeClad=2),
     'nodeClad of region heater is 2: give a node from 0 to 1'),
    ('lumped: nodeMatrix beyond the last node', 'hx',
     lumped(nodeMatrix=2, kappa=50),
     'nodeMatrix of region heater is 2: give a node from 0 to 1'),
    ('lumped: structure volume fraction 0', 'hx', lumped(alpha=0),
     'has a structure volume fraction of 0 in cell'),
    ('lumped: restart with another number of nodes', 'hx',
     restarted(lumped(), phase(lambda t: t
                               .replace('nodesNumber     2;', 'nodesNumber 3;')
                               .replace('(1e7 1e7 1e7)', '(1e7 1e7 1e7 1e7)')
                               .replace('(3e6 3e6)', '(3e6 3e6 3e6)')
                               .replace('(0.5 0.5)', '(0.4 0.3 0.3)')
                               .replace('(1 0)', '(1 0 0)'))),
     'has 2 nodes in cell'),
    ('fixedTemperature: profile 0 at t - dt', 'hx',
     fixed_temperature('(0 0) (10 700)'),
     'so the profile must stay above 0'),
    ('fixedTemperature: profile reaching 0 during the run', 'hx',
     fixed_temperature('(0 653.15) (0.005 0) (1 0)'),
     'so the profile must stay above 0'),
    ('lumped: volumeFractions with 3 values', 'hx', lumped(vf='(0.4 0.3 0.3)'),
     'volumeFractions of region heater has 3 values: give 2'),
    ('lumped: nodeFuel beyond the last node', 'hx', lumped(nodeFuel=2),
     'nodeFuel of region heater is 2: give a node from 0 to 1'),
    ('nuclearFuelPin: fuelMeshSize 1', 'hx', pin(fuelMeshSize=1),
     'fuelMeshSize and cladMeshSize of region heater are 1 and 4'),
    ('nuclearFuelPin: no gapH or gapHPowerDensity', 'hx', pin(gap=''),
     'provide the gap conductance, as a gapH value or a gapHPowerDensity'),
    ('non-integral pRefValue 101325.5 runs', 'hx',
     lambda c: edit(os.path.join(c, FV), lambda t: re.sub(
         r'(\n\s*pRefValue\s+)[^;]*;', r'\g<1>101325.5;', t, count=1)), None),
    ('regime map with a gap (interpolation) runs', 'hx',
     regime_map([('laminar', 0, 2000), ('turbulent', 4000, 1e9)]), None),
    ('drag with neither type nor localX/Y/Z', 'hx',
     phase(lambda t: re.sub(r'type\s+ReynoldsPower;',
                            'localz { type ReynoldsPower;', t, count=1)
           .replace('exp     -0.25;', 'exp -0.25; }', 1)),
     'has neither a type (isotropic drag) nor any of localX, localY, localZ'),
    ('overlapping oneParameter regimes', 'hx',
     regime_map([('laminar', 0, 3000), ('turbulent', 2000, 1e9)]),
     'Regimes laminar and turbulent of regime map regimeMapModel.lamTurb '
     'overlap'),
    ('overlapping regimes out of order, reversed', 'hx',
     regime_map([('turbulent', 1e9, 2000), ('laminar', 0, 3000)]),
     'Regimes laminar and turbulent of regime map regimeMapModel.lamTurb '
     'overlap'),
    ('onePhaseLegacy selected', 'hx',
     lambda c: edit(os.path.join(c, 'system/regionsDict'), lambda t: re.sub(
         r'(fluidRegion\s+)onePhase;', r'\1onePhaseLegacy;', t, count=1)),
     'Solver onePhaseLegacy does not exist'),
    ('powerDensityStructure of earlier versions', 'hx',
     lambda c: shutil.copy(os.path.join(c, '0/fluidRegion/T'),
                           os.path.join(c, '0/fluidRegion/'
                                        'powerDensityStructure')),
     'Field powerDensityStructure found in the start time'),
    ('initialPowerDensity of earlier versions', 'hx',
     phase(lambda t: t + '\ninitialPowerDensity\n{\n}\n'),
     'initialPowerDensity (power per unit volume of fluid) is replaced by '
     'initialCellPowerDensity'),
    ('FSILoop with onePhase as the fluid solver', 'fsi',
     lambda c: edit(os.path.join(c, 'system/regionsDict'), lambda t: re.sub(
         r'(fluid\s+)rhoPimpleFoam;', r'\1onePhase;', t, count=1)),
     'Fluid: 1(rhoPimpleFoam)'),
]


def main():
    shutil.rmtree(run, ignore_errors=True)
    os.makedirs(run)
    prepare_hx(os.path.join(run, 'base_hx'))
    prepare_fsi(os.path.join(run, 'base_fsi'))
    failed = 0
    print(f'{"entry":<44} {"exit":>5}  expected message found  result')
    for i, (name, base, change, expect) in enumerate(entries):
        case = os.path.join(run, f'{i:02d}')
        shutil.copytree(os.path.join(run, 'base_' + base), case)
        if change:
            change(case)
        log = os.path.join(case, 'log.GeN-Foam')
        rc = sh('GeN-Foam', case, log)
        with open(log) as f:
            text = ' '.join(f.read().split())
        if expect is None:
            ok, found = rc == 0, '-'
        else:
            found = ' '.join(expect.split()) in text
            ok = rc != 0 and found
        failed += not ok
        print(f'{name:<44} {rc:>5}  {str(found):<22}  '
              + ('passed' if ok else 'FAILED'))
    print(f'\n{len(entries) - failed} passed, {failed} failed')
    return failed


if __name__ == '__main__':
    sys.exit(main())
