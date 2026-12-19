"""
Writes the mesh, the zones and the prescribed fields of one run of the
twoPhaseCorrelations case (called by Allrun).

Usage: python3 inputs.py <run folder> water|sodium

A channel of 30 cells of 0.1 m along x, cross section 0.1 m x 0.1 m, empty
sides; each cell is its own cell zone z00 ... z29, with its own hydraulic
diameter Dh, structure volume fraction alpha_s and wall temperature T_w
(fixedTemperature power model, 100 m2/m3). Written:
  system/fluidRegion/blockMeshDict
  constant/fluidRegion/structure   (structureProperties, included by
                                    phaseProperties)
  0/fluidRegion/alpha.liquid, alpha.vapour, U.liquid, U.vapour, T.liquid,
                T.vapour, p, p_rgh
alpha.vapour is the vapour fraction normalised by the fluid fraction, a_v
(twoPhase multiplies both fractions by 1 - alpha_s at start-up). The
velocities are along x. The temperatures are those of the fluid set: about
the saturation temperature of water (TRACE) or sodium (Browning-Potter fit)
at the pressure of the cell, with offsets so that the wall is above and below
saturation and above and below the liquid.

Each row sits on one side of a switch or a limit of the models (see the
comments): a_v from 0 to 1 with cells on both sides of 1e-4 (one-phase switch
of the multipliers), 1e-3 (residualAlpha), 0.9 (spherical area), 0.957 and
0.99 (No-Kazimi), 0.99704 (Autruffe limit 0.005); profile-slip factors of
Bestion below 0.05, between 0.05 and 20 and above 20; pair Reynolds numbers
of Schiller-Naumann below the floor 10, below and above 1000; Martinelli
parameters on both sides of the limits; zero liquid velocity, zero vapour
velocity, zero relative velocity; pressures in the four ranges of the TRACE
saturation temperature of water (one below its clip at 610.8 Pa) and in the
three ranges of the Shah constants (p/35 MPa below 5e-4, between 5e-4 and
1.5e-3, above).
"""

import os
import sys

# a_v, U_l [m/s], U_v [m/s], p [Pa], Dh [m], alpha_s,
# water: T_l, T_v, T_w [K];  sodium: T_l, T_v, T_w [K]
CELLS = [
    (0.0,    1.0,  1.0,   1e5,     0.01,  0.3, 363.00, 373.00, 381.00, 1142.64, 1152.64, 1160.64),  # liquid only, U_r = 0
    (5e-05,  1.0,  1.3,   3e5,     0.005, 0.5, 402.70, 410.70, 420.70, 1285.19, 1293.19, 1303.19),  # above the one-phase switch 0.9999
    (0.0002, 1.0,  1.25,  1e6,     0.02,  0.1, 451.05, 472.05, 482.05, 1479.39, 1500.39, 1510.39),  # below it; a_v < residualAlpha
    (0.002,  0.5,  0.504, 9e4,     0.01,  0.3, 370.75, 368.25, 373.25, 1141.67, 1139.17, 1144.17),  # Re below 10; P_s > 20
    (0.01,   1.0,  1.5,   3e6,     0.01,  0.5, 508.70, 516.70, 551.70, 1717.75, 1725.75, 1760.75),
    (0.05,   2.0,  2.3,   7e6,     0.005, 0.1, 558.01, 559.01, 556.01, 1956.29, 1957.29, 1954.29),  # P_s < 0.05; wall below saturation
    (0.1,    1.0,  1.25,  1e7,     0.02,  0.3, 574.16, 589.16, 604.16, 2071.12, 2086.12, 2101.12),
    (0.2,    1.0,  1.02,  1.39e7,  0.01,  0.5, 606.23, 629.23, 617.23, 2207.53, 2230.53, 2218.53),  # P_s > 20
    (0.3,    1.0,  1.9,   1.4e7,   0.01,  0.1, 608.79, 607.79, 624.79, 2212.53, 2211.53, 2228.53),
    (0.3,    1.0,  1.238, 1.6e7,   0.005, 0.3, 620.96, 630.46, 650.46, 2271.47, 2280.97, 2300.97),  # P_s < 0.05
    (0.4,    1.0,  2.2,   2e7,     0.02,  0.5, 640.80, 638.80, 641.80, 2376.03, 2374.03, 2377.03),
    (0.5,    0.8,  1.6,   2.2e7,   0.01,  0.1, 640.84, 651.84, 691.84, 2415.01, 2426.01, 2466.01),
    (0.5,    0.0,  1.2,   6e4,     0.01,  0.3, 349.33, 379.33, 371.33, 1089.14, 1119.14, 1111.14),  # liquid at rest
    (0.6,    1.0,  3.0,   3e4,     0.005, 0.5, 339.32, 340.32, 339.32, 1031.24, 1032.24, 1031.24),  # wall below saturation (water)
    (0.7,    1.0,  1.05,  4.5e4,   0.02,  0.1, 351.03, 362.03, 360.03, 1070.20, 1081.20, 1079.20),  # P_s > 20
    (0.8,    0.5,  2.5,   1e4,     0.01,  0.3, 319.41, 318.91, 333.91,  946.69,  946.19,  961.19),  # P_s < 0.05
    (0.89,   1.0,  4.0,   500,     0.01,  0.5, 275.09, 278.09, 303.09,  771.72,  774.72,  799.72),  # p below 610.8 Pa
    (0.91,   1.0,  4.0,   2e4,     0.005, 0.1, 327.23, 353.23, 336.23,  993.83, 1019.83, 1002.83),
    (0.95,   0.5,  5.0,   9.1e4,   0.02,  0.3, 360.55, 368.55, 415.55, 1132.36, 1140.36, 1187.36),
    (0.96,   0.5,  6.0,   2.5e5,   0.02,  0.5, 396.71, 409.71, 411.71, 1260.46, 1273.46, 1275.46),
    (0.97,   0.3,  8.0,   5e5,     0.01,  0.1, 422.86, 423.86, 443.86, 1362.11, 1363.11, 1383.11),
    (0.98,   0.3,  10.0,  2e6,     0.005, 0.3, 485.46, 489.96, 492.96, 1620.95, 1625.45, 1628.45),
    (0.985,  0.2,  12.0,  5e6,     0.02,  0.5, 539.05, 557.05, 552.05, 1855.49, 1873.49, 1868.49),
    (0.9895, 0.2,  15.0,  8e6,     0.01,  0.1, 562.19, 566.19, 598.19, 1995.85, 1999.85, 2031.85),
    (0.992,  0.1,  15.0,  1.2e7,   0.01,  0.3, 587.81, 607.81, 600.81, 2140.80, 2160.80, 2153.80),
    (0.995,  0.1,  20.0,  1.8e7,   0.005, 0.5, 627.06, 630.06, 675.06, 2321.21, 2324.21, 2369.21),
    (0.998,  0.05, 20.0,  2.15e7,  0.02,  0.1, 643.89, 649.89, 656.89, 2408.51, 2414.51, 2421.51),  # above 0.99704
    (0.9995, 0.05, 25.0,  2.25e7,  0.01,  0.3, 649.25, 668.75, 668.75, 2432.86, 2452.36, 2452.36),
    (0.6,    1.1,  0.0,   2.5e7,   0.01,  0.5, 659.88, 655.88, 665.88, 2489.07, 2485.07, 2495.07),  # vapour at rest
    (1.0,    0.0,  10.0,  1.5e5,   0.005, 0.1, 378.15, 394.15, 399.15, 1193.10, 1209.10, 1214.10),  # vapour only
]

N = len(CELLS)
DX = 0.1
HEADER = 'FoamFile {{ version 2.0; format ascii; class {}; object {}; }}\n'


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(text)


def block_mesh():
    v = []
    for i in range(N + 1):
        x = round(i*DX, 10)
        v.append(f'    ({x} 0 0) ({x} 0.1 0) ({x} 0.1 0.1) ({x} 0 0.1)')
    blocks, sides = [], []
    for i in range(N):
        a, b = 4*i, 4*(i + 1)
        blocks.append(f'    hex ({a} {b} {b + 1} {a + 1} {a + 3} {b + 3} {b + 2} '
                      f'{a + 2}) z{i:02d} (1 1 1) simpleGrading (1 1 1)')
        sides.append(f'            ({a} {b} {b + 3} {a + 3}) '
                     f'({a + 1} {a + 2} {b + 2} {b + 1}) '
                     f'({a} {a + 1} {b + 1} {b}) ({a + 3} {b + 3} {b + 2} '
                     f'{a + 2})')
    return (HEADER.format('dictionary', 'blockMeshDict')
            + '// Written by inputs.py: one block, cell and cell zone per row'
            + ' of its table\nvertices\n(\n' + '\n'.join(v) + '\n);\n'
            + 'blocks\n(\n' + '\n'.join(blocks) + '\n);\n'
            + 'boundary\n(\n'
            + '    left { type patch; faces ((0 3 2 1)); }\n'
            + f'    right {{ type patch; faces (({4*N} {4*N + 1} {4*N + 2} '
            + f'{4*N + 3})); }}\n'
            + '    sides\n    {\n        type empty;\n        faces\n'
            + '        (\n' + '\n'.join(sides) + '\n        );\n    }\n);\n')


def structure(fluids):
    k = 8 if fluids == 'water' else 11
    out = ['// Written by inputs.py: Dh, alpha_s and wall temperature of each'
           ' zone']
    for i, c in enumerate(CELLS):
        out.append(f'z{i:02d}\n{{\n    Dh              {c[4]};\n'
                   f'    volumeFraction  {c[5]};\n    powerModel\n    {{\n'
                   f'        type            fixedTemperature;\n'
                   f'        volumetricArea  100;\n'
                   f'        T               {c[k]:.2f};\n    }}\n}}')
    return '\n'.join(out) + '\n'


def field(name, cls, dims, values):
    if cls == 'volVectorField':
        body = '\n'.join(f'({x!r} 0 0)' for x in values)
        typ = 'vector'
    else:
        body = '\n'.join(repr(float(x)) for x in values)
        typ = 'scalar'
    return (HEADER.format(cls, name) + f'dimensions {dims};\n'
            + f'internalField nonuniform List<{typ}> {N}\n(\n{body}\n);\n'
            + 'boundaryField\n{\n    "left|right" { type zeroGradient; }\n'
            + '    sides { type empty; }\n}\n')


def main():
    case, fluids = sys.argv[1], sys.argv[2]
    if fluids not in ('water', 'sodium'):
        sys.exit('inputs.py: fluid set must be water or sodium')
    T = (6, 7) if fluids == 'water' else (9, 10)
    write(f'{case}/system/fluidRegion/blockMeshDict', block_mesh())
    write(f'{case}/constant/fluidRegion/structure', structure(fluids))
    z = f'{case}/0/fluidRegion'
    col = list(zip(*CELLS))
    write(f'{z}/alpha.vapour', field('alpha.vapour', 'volScalarField',
                                     '[0 0 0 0 0 0 0]', col[0]))
    write(f'{z}/alpha.liquid', field('alpha.liquid', 'volScalarField',
                                     '[0 0 0 0 0 0 0]',
                                     [1 - a for a in col[0]]))
    write(f'{z}/U.liquid', field('U.liquid', 'volVectorField',
                                 '[0 1 -1 0 0 0 0]', col[1]))
    write(f'{z}/U.vapour', field('U.vapour', 'volVectorField',
                                 '[0 1 -1 0 0 0 0]', col[2]))
    write(f'{z}/T.liquid', field('T.liquid', 'volScalarField',
                                 '[0 0 0 1 0 0 0]', col[T[0]]))
    write(f'{z}/T.vapour', field('T.vapour', 'volScalarField',
                                 '[0 0 0 1 0 0 0]', col[T[1]]))
    for name in ('p', 'p_rgh'):
        write(f'{z}/{name}', field(name, 'volScalarField',
                                   '[1 -1 -2 0 0 0 0]', col[3]))


if __name__ == '__main__':
    main()
