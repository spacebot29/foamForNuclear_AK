"""
Set-up and checks of the nuclearFuelFMU case (run by Allrun).

    python3 test.py setup <variant> <case>   writes the inputs of a variant
    python3 test.py restartInputs <case>     changes the initial values that a
                                             restart must not use
    python3 test.py check                    checks the runs run/<variant>

The case is the heated channel of the verification case
thermalHydraulics/heatedChannelEnergyBalance turned along z: a structure of
volume fraction 0.6 over 0.25 < z < 0.75 heats a liquid entering at 500 K.
The structure is a nuclearFuelFMU power model with the power per unit cell
volume q = 6e7 W/m3 (cellPowerDensity), a fuel fraction f = 0.5 and a
volumetric area a = 400 m2/m3. The Python model fuelModel.py returns the
steady heat flux of the pins, q'' = f q'''_fuel/a, from the fuel power
density that GeN-Foam sends.

Variants (all with one pin and the Gaussian interpolation, except twoZones):
    heatFlux    one zone, heat flux input
    rhoCpdTdt   the stored power (rhoCpdTdtNameFromFMU) as the only input,
                0 at the steady state
    both        both inputs: the model returns 90 % of the power as heat flux
                and 10 % as stored power
    parallel    heatFlux on 4 processors, four slabs along z: the master holds
                no cell of the zone and no sampling point
    twoZones    two zones in one power model: heaterA with 3 pins and the
                polyharmonic spline, heaterB with one pin and the Gaussian
                interpolation
    ramp        heatFlux with a power rising linearly from 3e7 to 9e7 W/m3
                along the zone (same total)
    powerOff    heatFlux with the power switched off at 1e5 s
                (powerOffCriterionModel timeThreshold)
    relax       heatFlux with the four relaxation factors (Tstruct, Tfluid,
                Htc, PowerDensity) 0.5, run to 4e5 s
    restart     relax stopped at 1e5 s and restarted with other initTstruct
                and initHeatFlux, which a restart must not use
    parallelRestart
                restart on 4 processors
    fraction    heatFlux with fractionOfPowerFromNeutronics 0.5
    krigingBoth both, with kriging (spherical variogram) instead of the
                Gaussian interpolation
    factor      both, with the model returning 0.9 of the power as heat flux
                and 0.3 as stored power: the correction factor is 1/1.2
    factorParallel
                factor on 4 processors
    fine        heatFlux on a mesh three times finer along z, so that two
                cells in three lie between sampling points
    faces       heatFlux with the 11 sampling points on cell faces, from the
                bottom to the top face of the zone
    facesParallel
                faces on 4 processors (the faces at z = 0.25, 0.5 and 0.75
                are faces between processors)
    restartProcs
                relax stopped at 1e5 s in serial and restarted on 2
                processors
    tfuel       heatFlux with the fuel and cladding temperatures returned by
                the model (900 + 100 z and 700 + 100 z K)
    fuelLength  heatFlux with fuelLength 0.5 (the sampling length is 0.45)
    xy          2 x 2 cells in x-y (symmetry planes on the sides), the power
                tilted by quadrant, q = Q (1 +/- 0.5 +/- 0.25), 4 pins at
                the centres of the columns, Gaussian epsilon (27 27 40)
    xyParallelX, xyParallelXY
                xy on 2 processors (along x) and on 4 (along x and y)
    xyFace      the xy mesh with one pin on the face x = 0.05 between two
                columns
    xyFaceParallel
                xyFace on 2 processors along x (the pin is on the face
                between the processors)
    badEpsilon, badKriging, badPolyRow, badDuplicate
                twoZones with the three pins of heaterA interpolated with a
                Gaussian epsilon (0 0 1e4), which does not separate them,
                with an unknown kriging type, placed on one line in x-y with
                the polyharmonic spline, or with two at one position (with
                kriging): the construction must stop
    lattice     xy with the pins given as a 2 x 2 lattice (xyPosLattice),
                which lists them along y first
    uniformValue
                heatFlux with the model returning one value per line
    rhoCpdTdtShare
                the stored power as the only input, 0.25 of the power: the
                heat flux carries the rest
    badEpsilonZ, badEpsilonNeg, badNoInput, badSingleAxial
                heatFlux with epsilon (0 0 0) or (0 0 -40), without the
                heat-flux input, or with one axial location: the
                construction must stop

References, at the steady state (the power density is constant, so that the
heat flux returned is the steady one from the first exchange):
- the fuel power density sent to the FMU is q/f, and its normalised profile
  q(z)/integral of q along the line (trapezoidal, as the model integrates
  its samples): 1/L for a uniform power;
- the power reaches the liquid: m_dot c_p (T_out - T_in) = P = sum of q V
  over the zone, with m_dot = rho alpha U_in A, as in
  heatedChannelEnergyBalance (90 % of P in both, 0 after power off), and the
  powers printed by the model equal P for each zone (both: 0.9 P from the
  heat flux and 0.1 P stored);
- in each heated cell the surface temperature is T_s = T + q''/H, with
  q'' the heat flux of the cell and H the heat-transfer coefficient (field
  htc), and the temperatures sent to the FMU satisfy
  T_struct - T_fluid = q''/H_sent;
  With fractionOfPowerFromNeutronics r, the power density sent and the
  power are r times those of heatFlux. With the factor 1/1.2 (factor), the
  heat flux carries 0.75 P and the stored power 0.25 P;
- the parallel runs equal their serial runs, and restart, parallelRestart
  and restartProcs equal relax: the fields at the end, and the temperatures
  sent at the first exchange after the restart (1.1e5 s), which depend on
  what the restart reads;
- in xy each pin receives the power of its column (q/f), and the pin of
  xyFace that of the column of high x, which its cell is taken from; in
  tfuel the fuel and cladding temperatures of the cells are those returned;
  in fuelLength the average sent is the line integral divided by fuelLength;
- the relaxation acts once per exchange with the FMU: at the first exchange
  of relax the values sent are 0.5 times those of heatFlux plus 0.5 times
  the initial ones (initTstruct for the temperatures, 0 for H).
Tolerances, fixed before the runs: 1e-12 relative for the values sent to the
FMU (written with 17 digits), 1e-8 relative for temperatures and powers (the
coupled outer iterations converge to round-off in
heatedChannelEnergyBalance; here the surface temperature uses the fluid
temperature of the previous outer iteration), 1e-10 between runs that must
be equal, 1e-9 K for the temperature rise after power off. In fine and
faces the heat flux is interpolated between sampling points: 1e-3 for the
power and the temperature rise, 1e-2 for T_s - T in a cell and for the
temperatures sent from cells whose centre is not a sampling point. In xy
the Gaussian matrix of the 4 x 10 sampling points has a condition number of
1.9e9 (with the recommended epsilon, neighbouring pins correlated at 0.94),
so that the values at the sampling points are reproduced to about
1.9e9 x 1.1e-16 = 2e-7 (1.9e6 and 2e-10 for one pin): 1e-6.
"""

import json
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '../../verificationAndValidation/common'))
import verification as v  # noqa: E402

Q = 6e7          # cellPowerDensity, W/m3
F = 0.5          # fuelFraction
A_VOL = 400.0    # volumetricArea, m2/m3
SHARE = 0.9      # heat-flux share of the variant both
RAMP = (3e7, 9e7)

VARIANTS = ('heatFlux', 'rhoCpdTdt', 'both', 'parallel', 'twoZones', 'ramp',
            'powerOff', 'relax', 'restart', 'parallelRestart', 'restartProcs',
            'fraction', 'krigingBoth', 'factor', 'factorParallel', 'fine',
            'faces', 'facesParallel', 'tfuel', 'fuelLength', 'xy',
            'xyParallelX', 'xyParallelXY', 'xyFace', 'xyFaceParallel',
            'lattice', 'uniformValue', 'rhoCpdTdtShare')
# Decomposition (simple, n along x, y and z) of the parallel variants;
# restartProcs runs to 1e5 s in serial and restarts on 2 processors
NPROCS = {'parallel': (1, 1, 4), 'parallelRestart': (1, 1, 4),
          'restartProcs': (1, 1, 2), 'factorParallel': (1, 1, 4),
          'facesParallel': (1, 1, 4), 'xyParallelX': (2, 1, 1),
          'xyParallelXY': (2, 2, 1), 'xyFaceParallel': (2, 1, 1)}
# Variants set up as another one (then changed as below)
BASE = {'parallel': 'heatFlux', 'parallelRestart': 'restart',
        'restartProcs': 'restart', 'factorParallel': 'factor',
        'facesParallel': 'faces', 'xyParallelX': 'xy', 'xyParallelXY': 'xy',
        'xyFaceParallel': 'xyFace'}
# 2 x 2 cells in x-y, power tilted by quadrant: q = Q (1 + 0.5 sx + 0.25 sy),
# sx and sy = -1 in the low half and +1 in the high half of x and y
XY = ('xy', 'xyFace', 'lattice')
XY_PINS = ((0.025, 0.025), (0.075, 0.025), (0.025, 0.075), (0.075, 0.075))
# The same pins given as a 2 x 2 lattice (xyPosLattice), which lists them
# along y first: the order of the ports follows it
LATTICE_PINS = ((0.025, 0.025), (0.025, 0.075), (0.075, 0.025), (0.075, 0.075))
LATTICE = ('xyPosLattice { origin (0.05 0.05); type square; nElements (2 2); '
           'pitch 0.05; lattice (F F F F); }')
# Stored power returned as the only input, as a share of the power
STORED_ONLY = {'rhoCpdTdtShare': 0.25}
# One pin on the face x = 0.05 between the columns: it takes the column of
# high x (see findSamplingCells), which the balance checks do not apply to
NO_BALANCE = ('xyFace',)
FUEL_LENGTH = 0.5
FRACTION = {'fraction': 0.5}
INTERPOLATED = ('fine', 'faces', 'facesParallel')
# Shares of the power returned by the model as heat flux and stored power
SHARES = {'both': (SHARE, 1 - SHARE), 'krigingBoth': (SHARE, 1 - SHARE),
          'factor': (SHARE, 0.3), 'factorParallel': (SHARE, 0.3)}
# Inputs that must stop the construction, with the message expected in the log
NEGATIVE = {
    'badNoInput': 'gives neither heatFluxNameFromFMU nor '
                  'rhoCpdTdtNameFromFMU',
    'badDuplicate': 'have the same position',
    'badEpsilonNeg': 'the values must not be negative',
    'badEpsilon': 'give a non-zero epsilon in the direction in which they '
                  'differ',
    'badKriging': 'Unknown kriging type foo',
    'badPolyRow': 'lie in one plane (pins on one line in x-y, or a single '
                  'pin)',
    'badEpsilonZ': 'with 0 for z the axial locations of a line give '
                   'identical samples',
    'badSingleAxial': 'give at least two heights along each sampling line',
}
TWO_ZONE_NEGATIVE = ('badEpsilon', 'badKriging', 'badPolyRow', 'badDuplicate')
GAUSSIAN = ('radialBasisFunctionMethod   gaussian;\n'
            '            epsilon                     (0 0 40);')
AXIAL = '0.275 0.325 0.375 0.425 0.475 0.525 0.575 0.625 0.675 0.725'
POLYHARMONIC = 'radialBasisFunctionMethod   polyharmonicSpline;'

TWO_ZONES = '''    heaterA
    {
        Dh              0.005;
        volumeFraction  0.6;

        powerModel
        {
            type                        nuclearFuelFMU;
            volumetricArea              400;
            cellPowerDensity            6e7;
            fuelFraction                0.5;
            initTstruct                 600;

            // Three pins around the cell centre
            xPos                        (0.03 0.07 0.05);
            yPos                        (0.03 0.03 0.07);
            axialLocations              (0.275 0.325 0.375 0.425 0.475);
            axialLocationsNameToFMU     gfAxialLocationsA;

            radialBasisFunctionMethod   polyharmonicSpline;

            avgPowerDensityNameToFMU
                (gfAvgPowerDensityA0 gfAvgPowerDensityA1 gfAvgPowerDensityA2);
            axialProfilePowerDensityNameToFMU
            (
                gfAxialProfilePowerDensityA0
                gfAxialProfilePowerDensityA1
                gfAxialProfilePowerDensityA2
            );
            TstructNameToFMU            (gfTstructA0 gfTstructA1 gfTstructA2);
            TfluidNameToFMU             (gfTfluidA0 gfTfluidA1 gfTfluidA2);
            htcNameToFMU                (gfHtcA0 gfHtcA1 gfHtcA2);
            heatFluxNameFromFMU
                (gfSurfacePowerA0 gfSurfacePowerA1 gfSurfacePowerA2);
            initHeatFlux                1.5e5;
        }
    }

    heaterB
    {
        Dh              0.005;
        volumeFraction  0.6;

        powerModel
        {
            type                        nuclearFuelFMU;
            volumetricArea              400;
            cellPowerDensity            6e7;
            fuelFraction                0.5;
            initTstruct                 600;

            xPos                        (0.05);
            yPos                        (0.05);
            axialLocations              (0.525 0.575 0.625 0.675 0.725);
            axialLocationsNameToFMU     gfAxialLocationsB;

            radialBasisFunctionMethod   gaussian;
            epsilon                     (0 0 31);

            avgPowerDensityNameToFMU            (gfAvgPowerDensityB0);
            axialProfilePowerDensityNameToFMU   (gfAxialProfilePowerDensityB0);
            TstructNameToFMU                    (gfTstructB0);
            TfluidNameToFMU                     (gfTfluidB0);
            htcNameToFMU                        (gfHtcB0);
            heatFluxNameFromFMU                 (gfSurfacePowerB0);
            initHeatFlux                        1.5e5;
        }
    }
}

'''

DECOMPOSE = '''FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}}

numberOfSubdomains {n};

method          simple;

coeffs
{{
    n           ({nx} {ny} {nz});
}}
'''

HEATFLUX_PORT = ('heatFluxNameFromFMU                 (gfSurfacePowerA0);\n'
                 '            initHeatFlux                        1.5e5;')


def pins(variant):
    """{tag: (zone, axial-locations port)} of the variant."""
    if variant == 'twoZones' or variant in TWO_ZONE_NEGATIVE:
        return {**{f'A{i}': ('heaterA', 'gfAxialLocationsA') for i in range(3)},
                'B0': ('heaterB', 'gfAxialLocationsB')}
    if variant in ('xy', 'lattice'):
        return {f'A{i}': ('heater', 'gfAxialLocationsA') for i in range(4)}
    return {'A0': ('heater', 'gfAxialLocationsA')}


def tilt(ix, iy):
    """Power per unit cell volume of the column (ix, iy) of the xy mesh."""
    return Q*(1 + 0.5*(2*ix - 1) + 0.25*(2*iy - 1))


def to_xy(case):
    """2 x 2 cells in x-y with symmetry planes on the sides, and the power
    tilted by quadrant in the heater (cells numbered x first, then y, then z:
    20 cells per block, the heater in blocks 1 and 2)."""
    mesh = os.path.join(case, 'system/fluidRegion/blockMeshDict')
    m = open(mesh).read()
    assert m.count('(1 1 5)') == 4 and m.count('type empty;') == 1
    open(mesh, 'w').write(m.replace('(1 1 5)', '(2 2 5)')
                          .replace('type empty;', 'type symmetry;'))
    for name in ('T', 'U', 'p', 'p_rgh'):
        f = os.path.join(case, '0.orig/fluidRegion', name)
        t = open(f).read()
        assert t.count('type            empty;') == 1
        open(f, 'w').write(t.replace('type            empty;',
                                     'type            symmetry;'))
    values = []
    for c in range(80):
        block, ix, iy = c//20, c % 2, (c//2) % 2
        values.append(tilt(ix, iy) if block in (1, 2) else 0.0)
    write_power(case, values, 'symmetry')


def add_entry(text, entry):
    """Add an entry to the power model of the zone heater."""
    old = '            initTstruct                 600;\n'
    assert old in text
    return text.replace(old, old + '            ' + entry + '\n', 1)


def ramp_field(case):
    """0.orig/fluidRegion/cellPowerDensityStructure: a linear ramp over the
    10 cells of the zone (cells 5 to 14 along z), 0 elsewhere."""
    lo, hi = RAMP
    values = [0.0]*20
    for k in range(10):
        values[5 + k] = lo + (hi - lo)*k/9
    write_power(case, values, 'empty')


def write_power(case, values, sides):
    """0.orig/fluidRegion/cellPowerDensityStructure with these values."""
    body = '\n'.join(f'{x:.17g}' for x in values)
    with open(os.path.join(case, '0.orig/fluidRegion/T')) as f:
        header = f.read().split('dimensions')[0]
    header = header.replace('object      T;',
                            'object      cellPowerDensityStructure;')
    text = (header + 'dimensions      [1 -1 -3 0 0 0 0];\n\n'
            f'internalField   nonuniform List<scalar> {len(values)}\n(\n'
            f'{body}\n)\n;\n\n'
            'boundaryField\n{\n    left\n    {\n        type zeroGradient;\n'
            '    }\n    right\n    {\n        type zeroGradient;\n    }\n'
            f'    sides\n    {{\n        type {sides};\n    }}\n}}\n')
    path = os.path.join(case, '0.orig/fluidRegion/cellPowerDensityStructure')
    with open(path, 'w') as f:
        f.write(text)


def setup(variant, case):
    if variant not in VARIANTS and variant not in NEGATIVE:
        sys.exit(f'unknown variant {variant}')
    nprocs = NPROCS.get(variant)
    variant = BASE.get(variant, variant)
    phase = os.path.join(case, 'constant/fluidRegion/phaseProperties')
    text = open(phase).read()
    mesh = os.path.join(case, 'system/fluidRegion/blockMeshDict')

    if variant == 'twoZones' or variant in TWO_ZONE_NEGATIVE:
        start = text.index('    heater\n    {')
        text = text[:start] + TWO_ZONES + text[text.index('regimeMapModels'):]
        text = text.replace('"entry:heater:exit"',
                            '"entry:heaterA:heaterB:exit"')
        text = re.sub(r'(heatTransferModels\s*\{\s*)heater\b',
                      r'\1"heaterA:heaterB"', text)
    else:
        m = open(mesh).read()
        open(mesh, 'w').write(re.sub(r'\bheater[AB]\b', 'heater', m))
    if variant in TWO_ZONE_NEGATIVE:
        # The three pins of heaterA: a Gaussian epsilon that does not
        # separate them (the interpolation matrix would be singular), an
        # unknown kriging type, or pins on one line in x-y with the
        # polyharmonic spline (its matrix is then singular)
        assert POLYHARMONIC in text
        if variant == 'badPolyRow':
            for old, new in (('(0.03 0.07 0.05)', '(0.03 0.05 0.07)'),
                             ('(0.03 0.03 0.07)', '(0.05 0.05 0.05)')):
                assert old in text
                text = text.replace(old, new, 1)
        elif variant in ('badEpsilon', 'badKriging'):
            text = text.replace(POLYHARMONIC, {
                'badEpsilon': 'radialBasisFunctionMethod   gaussian;\n'
                              '            epsilon                     '
                              '(0 0 1e4);',
                'badKriging': 'radialBasisFunctionMethod   kriging;\n'
                              '            krigingOptions { type foo; a 1; '
                              'c 1; c0 0; }'}[variant])
    if variant == 'badNoInput':
        assert HEATFLUX_PORT in text
        text = text.replace(HEATFLUX_PORT, '')
    if variant == 'badDuplicate':
        # Kriging, so that only the check of the positions applies
        assert '(0.03 0.07 0.05)' in text and POLYHARMONIC in text
        text = text.replace('(0.03 0.07 0.05)', '(0.03 0.03 0.05)', 1)
        text = text.replace(
            POLYHARMONIC, 'radialBasisFunctionMethod   kriging;\n'
            '            krigingOptions { type spherical; a 0.2; c 1; c0 0; }')
    if variant == 'badEpsilonNeg':
        assert GAUSSIAN in text
        text = text.replace(GAUSSIAN, GAUSSIAN.replace('(0 0 40)', '(0 0 -40)'))
    if variant == 'tfuel':
        assert HEATFLUX_PORT in text
        text = text.replace(
            HEATFLUX_PORT, HEATFLUX_PORT + '\n'
            '            TFuelNameFromFMU                    (gfTFuelA0);\n'
            '            TCladNameFromFMU                    (gfTCladA0);')
    if variant == 'fuelLength':
        text = add_entry(text, f'fuelLength {FUEL_LENGTH};')
    if variant in XY:
        to_xy(case)
        if variant in ('xy', 'lattice'):
            single = ['(gfAvgPowerDensityA0)', '(gfAxialProfilePowerDensityA0)',
                      '(gfTstructA0)', '(gfTfluidA0)', '(gfHtcA0)',
                      '(gfSurfacePowerA0)']
            for name in single:
                assert name in text
                base = name[1:-3]
                text = text.replace(name, '(' + ' '.join(
                    f'{base}A{i}' for i in range(4)) + ')', 1)
            for old, new in (
                    ('xPos                        (0.05);',
                     'xPos (' + ' '.join(str(x) for x, _ in XY_PINS) + ');'),
                    ('yPos                        (0.05);',
                     'yPos (' + ' '.join(str(y) for _, y in XY_PINS) + ');'),
                    (GAUSSIAN, GAUSSIAN.replace('(0 0 40)', '(27 27 40)'))):
                assert old in text
                text = text.replace(old, new, 1)
            if variant == 'lattice':
                text = re.sub(r'xPos \([^)]*\);\s*yPos \([^)]*\);', LATTICE,
                              text, count=1)
                assert 'xyPosLattice' in text
        else:
            assert 'yPos                        (0.05);' in text
            text = text.replace('xPos                        (0.05);',
                                'xPos (0.05);').replace(
                'yPos                        (0.05);', 'yPos (0.025);')
    if variant == 'badSingleAxial':
        assert AXIAL in text
        text = text.replace(AXIAL, '0.475')
    if variant == 'rhoCpdTdtShare':
        assert HEATFLUX_PORT in text
        text = text.replace(
            HEATFLUX_PORT,
            'rhoCpdTdtNameFromFMU                (gfEnthalpyPowerA0);\n'
            '            initRhoCpdTdt                       0;')
    if variant == 'badEpsilonZ':
        assert GAUSSIAN in text
        text = text.replace(GAUSSIAN, GAUSSIAN.replace('(0 0 40)', '(0 0 0)'))
    if variant == 'krigingBoth':
        assert GAUSSIAN in text
        text = text.replace(
            GAUSSIAN, 'radialBasisFunctionMethod   kriging;\n'
            '            krigingOptions { type spherical; a 0.2; c 1; c0 0; }')
    if variant in FRACTION:
        text = add_entry(text, 'fractionOfPowerFromNeutronics '
                               f'{FRACTION[variant]};')
    if variant == 'fine':
        m = open(mesh).read()
        assert m.count('(1 1 5)') == 4
        open(mesh, 'w').write(m.replace('(1 1 5)', '(1 1 15)'))
    if variant == 'faces':
        assert AXIAL in text
        text = text.replace(AXIAL, '0.25 0.3 0.35 0.4 0.45 0.5 0.55 0.6 '
                                   '0.65 0.7 0.75')
    if variant == 'rhoCpdTdt':
        assert HEATFLUX_PORT in text
        text = text.replace(
            HEATFLUX_PORT,
            'rhoCpdTdtNameFromFMU                (gfEnthalpyPowerA0);\n'
            '            initRhoCpdTdt                       0;')
    if variant in ('both', 'krigingBoth', 'factor'):
        assert HEATFLUX_PORT in text
        text = text.replace(
            HEATFLUX_PORT, HEATFLUX_PORT + '\n'
            '            rhoCpdTdtNameFromFMU                (gfEnthalpyPowerA0);\n'
            '            initRhoCpdTdt                       0;')
    if variant == 'powerOff':
        text = add_entry(text, 'powerOffCriterionModel { type timeThreshold; '
                               'time 1e5; }')
    if variant in ('relax', 'restart'):
        for name in ('Tstruct', 'Tfluid', 'Htc', 'PowerDensity'):
            text = add_entry(text, f'relaxationFactor{name} 0.5;')
        # The values sent approach the steady ones by 0.5 per exchange: 40
        # exchanges (4e5 s) bring them within 1e-12
        control = os.path.join(case, 'system/controlDict')
        ct = open(control).read()
        assert re.search(r'\nendTime\s+2e5;', ct)
        open(control, 'w').write(re.sub(r'(\nendTime\s+)2e5;', r'\g<1>4e5;', ct))
    if variant == 'ramp':
        ramp_field(case)
    if nprocs:
        nx, ny, nz = nprocs
        for d in ('system', 'system/fluidRegion'):
            with open(os.path.join(case, d, 'decomposeParDict'), 'w') as f:
                f.write(DECOMPOSE.format(n=nx*ny*nz, nx=nx, ny=ny, nz=nz))
    open(phase, 'w').write(text)

    # Data of the Python model and ports of the coupling
    model, mapping, fromOF, toOF = {}, [], {}, {}
    both = ['gfSurfacePower', 'gfEnthalpyPower']
    outs = {'rhoCpdTdt': ['gfEnthalpyPower'],
            'rhoCpdTdtShare': ['gfEnthalpyPower'], 'both': both,
            'krigingBoth': both, 'factor': both}.get(
                variant, ['gfSurfacePower'])
    for tag, (zone, axial) in pins(variant).items():
        model[tag] = {'zone': zone, 'axialLocations': axial,
                      'fuelFraction': F, 'volumetricArea': A_VOL}
        if variant == 'fuelLength':
            model[tag]['fuelLength'] = FUEL_LENGTH
        if variant == 'tfuel':
            model[tag]['temperatures'] = True
        if variant == 'uniformValue':
            model[tag]['oneValue'] = True
        if variant in STORED_ONLY:
            model[tag]['storedShare'] = STORED_ONLY[variant]
        if variant in SHARES:
            model[tag]['heatFluxShare'], model[tag]['storedShare'] = \
                SHARES[variant]
        fromOF[axial] = 'STRING'
        fromOF['gfAvgPowerDensity' + tag] = 'REAL'
        for name in ('gfAxialProfilePowerDensity', 'gfTstruct', 'gfTfluid',
                     'gfHtc'):
            fromOF[name + tag] = 'STRING'
        for out in outs + (['gfTFuel', 'gfTClad'] if variant == 'tfuel'
                           else []):
            toOF[out + tag] = 'STRING'
    for name in list(fromOF) + list(toOF):
        mapping.append([name, name])
    with open(os.path.join(case, 'model.json'), 'w') as f:
        json.dump(model, f, indent=1)
    with open(os.path.join(case, 'FMU.json'), 'w') as f:
        json.dump({'mapping': mapping, 'from_OF': fromOF, 'to_OF': toOF}, f,
                  indent=1)


def restart_inputs(case):
    """Initial values a restart must not use: if it did, the run would
    differ from relax."""
    phase = os.path.join(case, 'constant/fluidRegion/phaseProperties')
    text = open(phase).read()
    for old, new in (('initTstruct                 600;',
                      'initTstruct                 300;'),
                     ('initHeatFlux                        1.5e5;',
                      'initHeatFlux                        1e5;')):
        assert old in text
        text = text.replace(old, new)
    open(phase, 'w').write(text)


def uncommented(path):
    with open(path) as f:
        text = re.sub(r'/\*.*?\*/', ' ', f.read(), flags=re.S)
    return re.sub(r'//[^\n]*', ' ', text)


def zone_cells(case, zone):
    text = uncommented(f'{case}/constant/fluidRegion/polyMesh/cellZones')
    m = re.search(re.escape(zone) + r'\s*\{\s*type\s+cellZone\s*;\s*'
                  r'cellLabels\s+List<label>\s+(\d+)\s*\(([^)]*)\)', text)
    return [int(c) for c in m.group(2).split()]


def last_time(case):
    return sorted((d for d in os.listdir(case)
                   if re.fullmatch(r'[0-9.e+-]+', d) and float(d) > 0),
                  key=float)[-1]


def printed_powers(log, zone):
    with open(log, errors='replace') as f:
        text = f.read()
    out = {}
    for key in ('heat flux', 'rhoCpdTdt', 'neutronics'):
        found = re.findall(re.escape(zone) + ':' + key + r'\s*=\s*(\S+) W',
                           text)
        out[key] = float(found[-1])
    return out


def last_records(case):
    records = {}
    with open(os.path.join(case, 'fuelModel.jsonl')) as f:
        for line in f:
            r = json.loads(line)
            records[r['port']] = r
    return records


def trapezoid(z, y):
    return sum((z[i + 1] - z[i])*(y[i] + y[i + 1])/2
               for i in range(len(z) - 1))


def rel(a, b):
    if b == 0:
        return 0.0 if a == 0 else float('inf')
    return abs(a - b)/abs(b)


def check():
    checks = v.Checks('nuclearFuelFMU: per-cell power and exchanges with an '
                      'FMU, heated channel')
    fields = {}
    for variant in VARIANTS:
        base = BASE.get(variant, variant)
        case = f'run/{variant}'
        t = last_time(case)
        region = f'{case}/{t}/fluidRegion'
        props = f'{case}/constant/fluidRegion/thermophysicalProperties'
        rho = v.read_scalar(props, 'rho')
        cp = v.read_scalar(props, 'Cp')
        Tin = v.read_patch(f'{region}/T', 'left')[0]
        Uin = v.read_patch(f'{region}/U', 'left')[0][2]
        A = 0.1*0.1
        T = v.read_field(f'{region}/T')
        V = A*1.0/len(T)                   # cells of equal length along z
        Ts = v.read_field(f'{region}/Tsurface.nuclearFuelFMU')
        Tfav = v.read_field(f'{region}/Tfav.nuclearFuelFMU')
        htc = v.read_field(f'{region}/htc')
        q = v.read_field(f'{region}/cellPowerDensityStructure')
        fields[variant] = (T, Ts, Tfav)

        zones = ['heaterA', 'heaterB'] if base == 'twoZones' else ['heater']
        cells = [c for z in zones for c in zone_cells(case, z)]
        mdot = rho*(1 - 0.6)*Uin*A
        log = f'{case}/log.GeN-Foam'

        if variant == 'powerOff':
            print(f'\n{variant} (time {t}): T_out - T_in = {T[-1] - Tin:.3g} K')
            checks.add(f'{variant}: |T_out - T_in| after power off, K',
                       abs(T[-1] - Tin), 0, 1e-9)
            r = last_records(case)['gfSurfacePowerA0']
            L = r['axialLocations'][-1] - r['axialLocations'][0]
            checks.add(f'{variant}: |power density sent| after power off',
                       abs(r['avgPowerDensity']), 0, 1e-12)
            checks.add(f'{variant}: profile sent after power off (uniform), '
                       'max rel.diff',
                       max(rel(p, 1/L) for p in r['profile']), 0, 1e-12)
            continue

        # Fraction of the power in the pins, and shares of it returned as
        # heat flux and as stored power (after the correction factor, which
        # brings their sum to 1 when both are inputs)
        r_n = FRACTION.get(variant, 1.0)
        hs, ss = SHARES.get(variant, (1.0, 0.0))
        factor = 1/(hs + ss) if variant in SHARES else 1.0
        heat = hs*factor
        if base in STORED_ONLY:
            # The heat flux is the power less the stored power received
            ss, factor = STORED_ONLY[base], 1.0
            heat = 1 - ss
        interp = variant in INTERPOLATED
        tolP = 1e-3 if interp else 1e-6 if base in ('xy', 'lattice') else 1e-8
        tolCell = (1e-2 if interp else 1e-6 if base in ('xy', 'lattice')
                   else 1e-8)

        # Outlet: the mean of the last layer of cells (columns of equal flow)
        nxy = len(T)//20
        Tout = sum(T[-nxy:])/nxy
        P = r_n*sum(q[i]*V for i in cells)
        dT = heat*P/(mdot*cp)
        print(f'\n{variant} (time {t}): P = {P:.10g} W, T_out - T_in = '
              f'{Tout - Tin:.12g} K, reference {dT:.12g} K')

        if base == 'tfuel':
            # Fuel and cladding temperatures received, interpolated to the
            # cell centres (the sampling points): 900 + 100 z and 700 + 100 z
            Tcav = v.read_field(f'{region}/Tcav.nuclearFuelFMU')
            zc = [(c + 0.5)*0.05 for c in range(len(T))]
            for name, field, T0 in (('fuel', Tfav, 900.0),
                                    ('cladding', Tcav, 700.0)):
                checks.add(f'{variant}: {name} temperature = {T0:g} + 100 z, '
                           'max rel.diff',
                           max(rel(field[i], T0 + 100*zc[i]) for i in cells),
                           0, 1e-8)

        if base not in NO_BALANCE:
            checks.add(f'{variant}: T_out - T_in', Tout - Tin, dT, tolP,
                       relative=True)
            err = max(rel(Ts[i] - T[i], heat*r_n*q[i]/(A_VOL*htc[i]))
                      for i in cells)
            checks.add(f'{variant}: T_s - T = q\'\'/H, max rel.diff', err, 0,
                       tolCell)

        for z in (zones if base not in NO_BALANCE else []):
            pz = r_n*sum(q[i]*V for i in zone_cells(case, z))
            pw = printed_powers(log, z)
            checks.add(f'{variant}: {z} power from the heat flux',
                       pw['heat flux'], heat*pz, tolP, relative=True)
            if variant in SHARES or base in STORED_ONLY:
                checks.add(f'{variant}: {z} stored power',
                           pw['rhoCpdTdt'], ss*factor*pz, 1e-8,
                           relative=True)
            checks.add(f'{variant}: {z} power of the neutronics',
                       pw['neutronics'], pz, 1e-12, relative=True)
        if variant in SHARES:
            checks.add(f'{variant}: correction factor applied',
                       applied_factor(log, zones[0]), factor, 1e-8,
                       relative=True)

        records = last_records(case)
        for port, r in sorted(records.items()):
            if port.startswith('gfEnthalpyPower') and variant in SHARES:
                continue
            z = r['axialLocations']
            L = z[-1] - z[0]
            if base == 'ramp':
                lo, hi = RAMP
                qs = [(lo + (hi - lo)*k/9)/F for k in range(10)]
                integral = trapezoid(z, qs)
                profile, avg = [x/integral for x in qs], integral/L
            elif base in ('xy', 'lattice'):
                x, y = (XY_PINS if base == 'xy' else LATTICE_PINS)[
                    int(port[-1])]
                profile, avg = [1/L]*len(z), tilt(int(x > 0.05), int(y > 0.05))/F
            elif base == 'xyFace':
                # The pin on x = 0.05 takes the column of high x
                profile, avg = [1/L]*len(z), tilt(1, 0)/F
            else:
                profile, avg = [1/L]*len(z), r_n*Q/F
                if base == 'fuelLength':
                    avg *= L/FUEL_LENGTH
            checks.add(f'{variant}: {port} power density received',
                       r['avgPowerDensity'], avg, 1e-12, relative=True)
            checks.add(f'{variant}: {port} profile received, max rel.diff',
                       max(rel(a, b) for a, b in zip(r['profile'], profile)),
                       0, 1e-12)
            Lp = FUEL_LENGTH if base == 'fuelLength' else L
            qws = [heat*F*r['avgPowerDensity']*Lp*p/A_VOL
                   for p in r['profile']]
            # A zero H sent (a point outside the zone) fails the check
            dts = [rel(a - b, qw/h) if h > 0 else float('inf')
                   for a, b, h, qw in
                   zip(r['gfTstruct'], r['gfTfluid'], r['gfHtc'], qws)]
            checks.add(f'{variant}: {port} T_struct - T_fluid sent, max '
                       'rel.diff', max(dts), 0,
                       1e-2 if base == 'faces' else tolCell)
            if base == 'faces':
                # The end points are on the faces of the zone: they must
                # take the cells of the zone (no value from outside it)
                checks.add_minimum(f'{variant}: {port} lowest T_struct sent, '
                                   'K', min(r['gfTstruct']), Tin)

    for a, b in (('parallel', 'heatFlux'), ('restart', 'relax'),
                 ('parallelRestart', 'relax'), ('restartProcs', 'relax'),
                 ('factorParallel', 'factor'), ('facesParallel', 'faces'),
                 ('xyParallelX', 'xy'), ('xyParallelXY', 'xy'),
                 ('xyFaceParallel', 'xyFace')):
        for k, name in enumerate(('T', 'T_s', 'Tfav')):
            fa, fb = fields[a][k], fields[b][k]
            checks.add(f'{a} against {b}: {name}, max rel.diff',
                       max(rel(x, y) for x, y in zip(fa, fb) if y != 0), 0,
                       1e-10)
    # Values sent from points on faces between cells or processors, and from
    # lines cut by processor boundaries
    for a, b in (('facesParallel', 'faces'), ('xyParallelX', 'xy'),
                 ('xyParallelXY', 'xy'), ('xyFaceParallel', 'xyFace')):
        ra, rb = last_records(f'run/{a}'), last_records(f'run/{b}')
        for name in ('gfTstruct', 'gfTfluid', 'gfHtc', 'profile'):
            checks.add(f'{a} against {b}: {name} sent, max rel.diff',
                       max(rel(x, y) for port in rb
                           for x, y in zip(ra[port][name], rb[port][name])),
                       0, 1e-10)
    # Inputs that must stop the construction
    for variant, message in NEGATIVE.items():
        log = f'run/{variant}/log.GeN-Foam'
        with open(log, errors='replace') as f:
            text = f.read()
        stopped = 'FOAM FATAL' in text and message in ' '.join(text.split())
        checks.add(f'{variant}: stops with "{message}" (1 = yes)',
                   1 if stopped else 0, 1, 0)
    # First exchange after the restart (1.1e5 s): it uses the surface
    # temperature, the relaxation state and the heat flux read at the restart
    for c in ('restart', 'parallelRestart', 'restartProcs'):
        ra = first_record_after(f'run/{c}', 1e5)
        rb = record_at('run/relax', ra['t'])
        for name in ('gfTstruct', 'gfTfluid', 'gfHtc'):
            checks.add(f'{c} against relax: {name} sent at {ra["t"]:g} s, '
                       'max rel.diff',
                       max(rel(x, y) for x, y in zip(ra[name], rb[name])), 0,
                       1e-10)
    # Relaxation once per exchange: at the first exchange the runs relax and
    # heatFlux have the same history, so that relax sends 0.5 x the values
    # of heatFlux + 0.5 x the initial ones
    ra = first_record_after('run/relax', 0)
    rb = first_record_after('run/heatFlux', 0)
    for name, init in (('gfTstruct', 600.0), ('gfTfluid', 600.0),
                       ('gfHtc', 0.0)):
        checks.add(f'relax: {name} sent at the first exchange ({ra["t"]:g} '
                   's) = 0.5 heatFlux + 0.5 initial, max rel.diff',
                   max(rel(x, 0.5*y + 0.5*init)
                       for x, y in zip(ra[name], rb[name])), 0, 1e-10)
    return checks.report()


def applied_factor(log, zone):
    with open(log, errors='replace') as f:
        found = re.findall(r'Applied correction factor in cellZone '
                           + re.escape(zone) + r':\s*(\S+)', f.read())
    return float(found[-1])


def first_record_after(case, t0):
    with open(os.path.join(case, 'fuelModel.jsonl')) as f:
        for line in f:
            r = json.loads(line)
            if r['t'] > t0*(1 + 1e-12):
                return r
    raise ValueError(f'{case}: no exchange after {t0}')


def record_at(case, t):
    with open(os.path.join(case, 'fuelModel.jsonl')) as f:
        for line in f:
            r = json.loads(line)
            if abs(r['t'] - t) <= 1e-9*t:
                return r
    raise ValueError(f'{case}: no exchange at {t}')


if __name__ == '__main__':
    if len(sys.argv) == 4 and sys.argv[1] == 'setup':
        setup(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 3 and sys.argv[1] == 'restartInputs':
        restart_inputs(sys.argv[2])
    elif sys.argv[1:] == ['check']:
        sys.exit(1 if check() else 0)
    else:
        sys.exit(__doc__)
