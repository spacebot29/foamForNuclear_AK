"""
Writes the inputs of the SN slab benchmarks of Sood, Forster and Parsons,
"Analytical Benchmark Test Set for Criticality Code Verification", LA-13511
(1999), one group, Pu-239, bare slab, critical half-thickness r_c (Fig. 1):

  PUa-1-0-SL  Table 5: nu 3.24, Sigma_f 0.081600, Sigma_c 0.019584,
              Sigma_s 0.225216, Sigma_t 0.32640 1/cm; Table 6: r_c 1.853722 cm
  PUa-1-2-SL  Table 24: nu 2.5, Sigma_f 0.266667, Sigma_c 0, Sigma_s0 0.733333,
              Sigma_s1 0.20, Sigma_s2 0.075, Sigma_t 1.0 1/cm; Table 25:
              r_c 0.76378 cm (P1 and P2 scattering)

keff = 1 for the transport equation. Written in SI units (1/m, m) to
data/nuclearData.<problem> and data/thickness.<problem>, and the quadrature
data/quadratureSet_doubleGauss8: per octant, the 8 Gauss-Legendre points of
mu in (0, 1) (half-range or double Gauss: the angular flux at a vacuum face
is discontinuous at mu = 0, which full-range sets resolve slowly), each at
the azimuth 45 degrees, weights summing to pi/2 per octant as in the sets of
reactorCases/Godiva_SN. Run once; the files are kept with the case.
"""

import math

HEADER = '''/*--------------------------------*- C++ -*----------------------------------*\\
\\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      %s;
}
// Written by makeData.py: %s

'''

problems = {
    'PUa-1-0-SL': dict(nu=3.24, sf=0.081600, sc=0.019584, s=[0.225216],
                       st=0.32640, rc=1.853722),
    'PUa-1-2-SL': dict(nu=2.5, sf=0.266667, sc=0.0,
                       s=[0.733333, 0.20, 0.075], st=1.0, rc=0.76378),
}

for name, p in problems.items():
    s = [x*100 for x in p['s']]                     # 1/m
    st, nsf = p['st']*100, p['nu']*p['sf']*100
    removal = st - s[0]
    matrices = ''.join(
        f'                scatteringMatrixP{l} 1 1 ( ( {s[l]:.6f} ) );\n'
        for l in range(len(s)))
    text = HEADER % ('nuclearData', f'{name}, LA-13511') + f'''energyGroups    1;
precGroups      1;
xsVariables
{{}}
states
(
    reference
    {{
        zones
        (
            zone0
            {{
                fuelFraction    1;
                sigmaRemoval    nonuniform List<scalar> 1 ({removal:.6f});
                nuSigmaEff      nonuniform List<scalar> 1 ({nsf:.6f});
                sigmaPow        nonuniform List<scalar> 1 (1);
{matrices}                discFactor      nonuniform List<scalar> 1 (1);
                chiPrompt       nonuniform List<scalar> 1 (1);
                chiDelayed      nonuniform List<scalar> 1 (1);
                IV              nonuniform List<scalar> 1 (1e-07);
                D               nonuniform List<scalar> 1 ({1/(3*st):.8f});
                integralFlux    nonuniform List<scalar> 1 (1);
                lambda          nonuniform List<scalar> 1 (0.1);
                Beta            nonuniform List<scalar> 1 (0.0065);
            }}
        );
    }}
);
'''
    open(f'data/nuclearData.{name}', 'w').write(text)
    open(f'data/thickness.{name}', 'w').write(f'{2*p["rc"]/100:.8f}\n')

# Gauss-Legendre points on (0, 1)
n = 8
mus, ws = [], []
for i in range(1, n + 1):
    x = math.cos(math.pi*(i - 0.25)/(n + 0.5))
    for _ in range(100):
        p0, p1 = 1.0, x
        for k in range(1, n):
            p0, p1 = p1, ((2*k + 1)*x*p1 - k*p0)/(k + 1)
        dp = n*(x*p1 - p0)/(x*x - 1)
        dx = p1/dp
        x -= dx
        if abs(dx) < 1e-16:
            break
    mus.append((x + 1)/2)
    ws.append(1/((1 - x*x)*dp*dp))           # (2/((1-x^2)P'^2))/2: sum 1
ux = [math.sqrt((1 - m*m)/2) for m in mus]
w = [x*math.pi/2 for x in ws]


def lst(values):
    return (f'nonuniform List<scalar> {len(values)} (\n'
            + ''.join(f'    {v:.16e}\n' for v in values) + ');\n')


text = HEADER % ('quadratureSet', 'double Gauss, 8 polar points per '
                 'half-range, azimuth 45 degrees')
text += f'discreteDirectionsOct {n};\n'
text += 'directionUxOct ' + lst(ux) + 'directionUyOct ' + lst(ux)
text += 'directionUzOct ' + lst(mus) + 'directionWeightsOct ' + lst(w)
open('data/quadratureSet_doubleGauss8', 'w').write(text)
