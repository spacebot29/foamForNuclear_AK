#!/usr/bin/env python3
"""
Writes one OFFBEAT case of the tied-friction verification (1.5D rod,
modifiedPlaneStrain, frictionModel tied) with prescribed temperatures.

Geometry: solid fuel cylinder inside a clad tube, wedge mesh, N slices of the
same height for fuel and clad (one axial cell each), stack on the bottom
plug. Materials: UO2 and Zircaloy with constant E, nu, alpha (nu = 0 so that
the axial strain does not change the contact pressure). The temperature of
each slice and time step is given by the case and read by the
readTemperature thermal solver from constant/timeDependentInput/<time>/T.

Usage from a case script:
    from makeCase import Rod, writeCase
    writeCase("path/to/case", Rod(N=10, mu=0.05), T)  # T[step][slice] (fuel, clad)
"""

import math
import os
import shutil

import numpy as np

HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     |
    \\\\  /    A nd           | www.openfoam.com
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       %s;
    location    "%s";
    object      %s;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

"""


class Rod:
    """Geometry, materials and loads of the base case (SI units)."""

    def __init__(self, N=10, mu=0.05, H=0.1, Rf=4.1e-3, gap=1e-6, Rco=4.75e-3,
                 EF=200e9, EC=100e9, alphaF=10e-6, alphaC=6e-6, Tref=293.0,
                 pCool=15e6, pGas=1e5, nrF=20, nrC=8, relax=1.0,
                 fuelColumnTension=False, dt=1.0,
                 maxIterSpring=100, precisionSpring=1e-8, z0=0.0, cps=1,
                 springModulus=0.0, springPreCompression=0.0, pCoolTable=None):
        self.__dict__.update(locals())
        del self.__dict__["self"]

    def pCoolAt(self, t):
        """Coolant pressure at time t: pCool, or the (time, pressure) table
        pCoolTable (linear in between, clamped)."""
        if self.pCoolTable is None:
            return self.pCool
        tt, pp = zip(*self.pCoolTable)
        return float(np.interp(t, tt, pp))

    @property
    def Rci(self):
        return self.Rf + self.gap

    @property
    def h(self):
        return self.H/self.N

    @property
    def AF(self):
        return math.pi*self.Rf**2

    @property
    def AC(self):
        return math.pi*(self.Rco**2 - self.Rci**2)


def uniformRamp(N, nRamp=10, T0=293.0, T1=593.0, nFlat=1):
    """Same temperature in fuel and clad: nFlat steps at T0, then nRamp steps
    up to T1. The first step of a run is flat (a temperature change in the
    first step gave a 1 N offset in the bottom slice before the old-time
    strain fix, see README)."""
    out = []
    for s in range(nFlat + nRamp + 1):
        Tn = T0 + (T1 - T0)*max(0, s - nFlat)/nRamp
        out.append(([Tn]*N, [Tn]*N))
    return out


def cycle(N, levels, dT=150.0, nPhase=10, T0=293.0, nFlat=2):
    """Same temperature in fuel and clad: nFlat steps at T0, then nPhase
    steps from each level to the next; a level is the temperature rise in
    units of dT, starting from 0 (e.g. heat, cool, reheat: (1, 0, 1))."""
    out = [([T0]*N, [T0]*N) for s in range(nFlat + 1)]
    cur = 0.0
    for level in levels:
        for k in range(1, nPhase + 1):
            Tn = T0 + dT*(cur + (level - cur)*k/nPhase)
            out.append(([Tn]*N, [Tn]*N))
        cur = level
    return out


def coolantForContact(r, T, pContact):
    """Coolant pressure of each step that keeps the interface pressure of
    the exact thick-tube (Lame) solution at pContact for the uniform slice
    temperatures T[step] (rigid contact; the interface pressure is linear in
    the coolant pressure once the gap is closed)."""
    import frictionReference as ref

    out = []
    for fuel, clad in T:
        epsF = r.alphaF*(fuel[0] - r.Tref)
        epsC = r.alphaC*(clad[0] - r.Tref)

        def p(pCool):
            return ref.contactPressure(r.Rf, r.gap, r.Rco, r.EF, r.EC,
                                       epsF, epsC, pCool)

        p1, p2 = p(100e6), p(200e6)
        out.append(100e6 + (pContact - p1)*100e6/(p2 - p1))
    return out


def openFirstStep(r, pCool):
    """Coolant pressure table: none in the first step (gap open), then
    pCool[step] (list over the steps, entry 0 unused)."""
    return [(0.0, 0.0), (r.dt, 0.0)] + \
        [(s*r.dt, pCool[s]) for s in range(2, len(pCool))]


def _write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def blockMeshDict(r):
    th = math.tan(math.radians(0.125))
    mm = 1e3
    Rf, Ri, Ro, H = r.Rf*mm, r.Rci*mm, r.Rco*mm, r.H*mm
    z0 = r.z0*mm
    H = H + z0

    def v(x, z, s):
        return "    (%.12g %.12g %.12g)\n" % (x, s*x*th, z + (z0 if z == 0 else 0.0))

    verts = (v(0, 0, -1) + v(Rf, 0, -1) + v(Rf, 0, 1) + v(0, 0, 1)
             + v(0, H, -1) + v(Rf, H, -1) + v(Rf, H, 1) + v(0, H, 1)
             + v(Ri, 0, -1) + v(Ro, 0, -1) + v(Ro, 0, 1) + v(Ri, 0, 1)
             + v(Ri, H, -1) + v(Ro, H, -1) + v(Ro, H, 1) + v(Ri, H, 1))

    text = HEADER % ("dictionary", "system", "blockMeshDict")
    text += "convertToMeters 0.001;\n\nvertices\n(\n%s);\n\n" % verts
    text += ("blocks\n(\n"
             "    hex (0 1 2 3 4 5 6 7) fuel (%d 1 %d) simpleGrading (1 1 1)\n"
             "    hex (8 9 10 11 12 13 14 15) cladding (%d 1 %d) "
             "simpleGrading (1 1 1)\n);\n\nedges\n(\n);\n\n"
             % (r.nrF, r.N*r.cps, r.nrC, r.N*r.cps))
    text += """boundary
(
    fuelBottom { type empty; faces ((0 3 2 1)); }
    fuelTop { type empty; faces ((4 5 6 7)); }
    fuelOuter
    {
        type regionCoupledOFFBEAT;
        neighbourPatch cladInner;
        neighbourRegion region0;
        owner true;
        updateAMI false;
        faces ((1 2 6 5));
    }
    fuelFront { type wedge; faces ((0 1 5 4)); }
    fuelBack { type wedge; faces ((3 7 6 2)); }
    cladBottom { type empty; faces ((8 11 10 9)); }
    cladTop { type empty; faces ((12 13 14 15)); }
    cladInner
    {
        type regionCoupledOFFBEAT;
        neighbourPatch fuelOuter;
        neighbourRegion region0;
        owner false;
        updateAMI false;
        faces ((8 12 15 11));
    }
    cladOuter { type patch; faces ((9 10 14 13)); }
    cladFront { type wedge; faces ((8 9 13 12)); }
    cladBack { type wedge; faces ((11 15 14 10)); }
);

mergePatchPairs
(
);
"""
    return text


def solverDict(r):
    def mat(name, typ, E, alpha, extra=""):
        return """    %s
    {
        type                %s;
        Tref                Tref [0 0 0 1 0] %g;
        YoungModulus        { type constant; value %g; }
        PoissonRatio        { type constant; value 0; }
        thermalExpansion    { type constant; value %g; }
        conductivity        { type constant; value 3; }
        heatCapacity        { type constant; value 300; }
        density             { type constant; value 8000; }
        emissivity          { type constant; value 0.8; }
%s        nSlices             %d;
        rheologyModel       elasticity;
    }
""" % (name, typ, r.Tref, E, alpha, extra, r.N)

    fuelExtra = ("        enrichment          0.04;\n"
                 "        rGrain              1e-5;\n"
                 "        theoreticalDensity  10960;\n"
                 "        densityFraction     0.95;\n"
                 "        dishFraction        0.0;\n"
                 "        outerPatch          \"fuelOuter\";\n")

    text = HEADER % ("dictionary", "constant", "solverDict")
    text += """thermalSolver           readTemperature;
mechanicsSolver         smallStrain;
neutronicsSolver        fromLatestTime;
elementTransport        fromLatestTime;

materialProperties      byZone;
rheology                byMaterial;

heatSource              fromLatestTime;
burnup                  fromLatestTime;
fastFlux                fromLatestTime;
sliceMapper             byMaterial;
gapGas                  Frapcon;
fgr                     none;
corrosion               fromLatestTime;

globalOptions
{
    pinDirection        (0 0 1);
    reactorType         "LWR";
}

thermalSolverOptions
{
    heatFluxSummary     off;
}

rheologyOptions
{
    thermalExpansion    on;
    modifiedPlaneStrain on;

    // Spring between fuel and clad tops (0: none); no coolant load on the
    // clad ends (the radial coolant pressure acts through the cladOuter
    // boundary condition)
    springModulus       %g;
    springPreCompression %g;
    coolantPressureList
    {
        file            "$FOAM_CASE/constant/lists/zeroPressure";
        outOfBounds     clamp;
    }

    frictionModel       tied;
    frictionCoefficient %g;
    frictionSaturationPressure 1e6;
    relax               %g;
    fuelColumnTension   %s;
    maxIterSpring       %d;
    precisionSpring     %g;
    outerPatch          "fuelOuter";
}

mechanicsSolverOptions
{
    forceSummary        off;
    cylindricalStress   off;
}

gapGasOptions
{
    gapPatches ( fuelOuter cladInner );
    holePatches ();
    topFuelPatches ( fuelTop );
    bottomFuelPatches ( fuelBottom );

    gapVolumeOffset 0.0;
    gasReserveVolume 0.0;
    gasReserveTemperature 293.15;
}

materials
{
""" % (r.springModulus, r.springPreCompression, r.mu, r.relax,
       "true" if r.fuelColumnTension else "false",
       r.maxIterSpring, r.precisionSpring)
    text += mat("fuel", "UO2", r.EF, r.alphaF, fuelExtra)
    text += mat("cladding", "Zircaloy", r.EC, r.alphaC)
    text += "}\n"
    return text


def controlDict(r, nSteps):
    text = HEADER % ("dictionary", "system", "controlDict")
    text += """libs            ( "liboffbeat.so" );
application     offbeat;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         %g;
deltaT          %g;
writeControl    timeStep;
writeInterval   %d;
purgeWrite      0;
writeFormat     ascii;
timeFormat      general;
timePrecision   10;
writePrecision  10;
adjustTimeStep  off;
runTimeModifiable false;

DebugSwitches
{
    byMaterial      1;
}
""" % (nSteps*r.dt, r.dt, nSteps)
    return text


FVSCHEMES = """ddtSchemes { default Euler; }
d2dt2Schemes { default Euler; }
gradSchemes { default leastSquaresImplicitContact; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
fluxRequired { default no; D; T; }
"""

FVSOLUTION = """solvers
{
    D { solver PCG; preconditioner FDIC; tolerance 1e-10; relTol 0.1; }
    T { solver PCG; preconditioner FDIC; tolerance 1e-10; relTol 0.1; }
}

stressAnalysis
{
    nCorrectors { default 1; D 10; }
    maxOuterIter    1000;
    referencePairs  ( );
    D               ( 1e-06 1 1e-06 );
    T               1e-05;
    useRelResD      off;
    useRelResT      off;
    absErrD         1e-11;
    absErrT         0.0001;
}

relaxationFactors
{
    fields { D 0.9; T 0.8; }
}
"""


def _patchesT():
    return """    fuelBottom { type empty; }
    fuelTop { type empty; }
    fuelOuter { type zeroGradient; }
    fuelFront { type wedge; }
    fuelBack { type wedge; }
    cladBottom { type empty; }
    cladTop { type empty; }
    cladInner { type zeroGradient; }
    cladOuter { type zeroGradient; }
    cladFront { type wedge; }
    cladBack { type wedge; }
"""


def fieldT(r, values, location):
    """T file; values = nonuniform list over the cells (fuel cells first)
    or one number."""
    text = HEADER % ("volScalarField", location, "T")
    text += "dimensions      [0 0 0 1 0 0 0];\n\n"
    if isinstance(values, (int, float)):
        text += "internalField   uniform %.10g;\n\n" % values
    else:
        text += "internalField   nonuniform List<scalar>\n%d\n(\n" % len(values)
        text += "".join("%.10g\n" % x for x in values)
        text += ")\n;\n\n"
    text += "boundaryField\n{\n" + _patchesT() + "}\n"
    return text


def fieldD(r):
    text = HEADER % ("volVectorField", "0", "D")
    text += """dimensions      [0 1 0 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    fuelBottom { type empty; }
    fuelTop { type empty; }
    "fuelOuter|cladInner"
    {
        type            implicitGapContact;
        patchType       regionCoupledOFFBEAT;
        glued           off;
        penaltyFactor   0.1;
        penaltyFactorFriction 0.0;
        penaltyFactorDashpot  0.0;
        frictionCoefficient   0.0;
        relax           0.1;
        value           $internalField;
    }
    fuelFront { type wedge; }
    fuelBack { type wedge; }
    cladBottom { type empty; }
    cladTop { type empty; }
    cladOuter
    {
        type            coolantPressure;
        coolantPressureList
        {
            file            "$FOAM_CASE/constant/lists/systemPressure";
            outOfBounds     clamp;
        }
        traction        uniform (0 0 0);
        pressure        uniform %g;
        relax           1;
        value           uniform (0 0 0);
    }
    cladFront { type wedge; }
    cladBack { type wedge; }
}
""" % r.pCoolAt(0.0)
    return text


def fieldGapGas(r):
    text = HEADER % ("dictionary", "0", "gapGas")
    text += """massFractions { Ar 0; He 1; Kr 0; Ne 0; Rn 0; Xe 0; };

gasPressureType     fixed;
gasPressure         %g;
""" % r.pGas
    return text


def writeCase(path, r, T):
    """T[step] = (list of N fuel temperatures, list of N clad temperatures),
    both ordered from the bottom up, for step = 1..nSteps (T[0] is the
    initial state and is written to 0/T)."""
    if os.path.exists(path):
        shutil.rmtree(path)

    nSteps = len(T) - 1

    _write(path + "/system/blockMeshDict", blockMeshDict(r))
    _write(path + "/system/controlDict", controlDict(r, nSteps))
    _write(path + "/system/fvSchemes", HEADER % ("dictionary", "system", "fvSchemes") + FVSCHEMES)
    _write(path + "/system/fvSolution", HEADER % ("dictionary", "system", "fvSolution") + FVSOLUTION)
    _write(path + "/constant/solverDict", solverDict(r))
    if r.pCoolTable is None:
        table = [(0.0, r.pCool), (1e9, r.pCool)]
    else:
        table = r.pCoolTable
    _write(path + "/constant/lists/systemPressure",
           "(\n" + "".join("(%.12g %.12g)\n" % tp for tp in table) + ")\n")
    _write(path + "/constant/lists/zeroPressure", "(\n(0 0)\n(1e9 0)\n)\n")
    _write(path + "/0/D", fieldD(r))
    _write(path + "/0/gapGas", fieldGapGas(r))

    def cellValues(step):
        fuel, clad = T[step]
        return ([fuel[k] for k in range(r.N) for c in range(r.cps)
                 for i in range(r.nrF)]
                + [clad[k] for k in range(r.N) for c in range(r.cps)
                   for i in range(r.nrC)])

    _write(path + "/0/T", fieldT(r, cellValues(0), "0"))

    for step in range(1, nSteps + 1):
        name = "%g" % (step*r.dt)
        _write(path + "/constant/timeDependentInput/%s/T" % name,
               fieldT(r, cellValues(step), "constant/timeDependentInput/" + name))

    _write(path + "/Allrun", """#!/bin/bash
cd ${0%/*} || exit 1
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"
runApplication blockMesh
runApplication offbeat
""")
    os.chmod(path + "/Allrun", 0o755)
