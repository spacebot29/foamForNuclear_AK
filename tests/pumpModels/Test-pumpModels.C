/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
-------------------------------------------------------------------------------
License
    This file is part of GeN-Foam.

    GeN-Foam is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    GeN-Foam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Description
    Unit tests for the homologousPumpModel four-quadrant head dispatch and
    the pumpInertiaModel coastdown ODE integrator.

    Both classes expose their mathematical core without needing a running
    OpenFOAM mesh/solver, so these tests are standalone executables.

\*---------------------------------------------------------------------------*/

#include "OTstream.H"
#include "IOmanip.H"
#include "scalarField.H"
#include "IStringStream.H"

#include "homologousPumpModel.H"
#include "pumpInertiaModel.H"

using namespace Foam;

// * * * * * * * * * * * * * * * Helper utilities  * * * * * * * * * * * * * //

scalar relativeError(scalar value, scalar ref)
{
    return 2.0*mag((ref - value)/(ref + value));
}


void printSummary(const int nFailed, const int nCorrect)
{
    if (nFailed == 0)
    {
        Info << "\033[32m" << "passed" << "\033[0m"
             << " with " << nCorrect << " points"
             << endl << endl;
    }
    else
    {
        Info << endl;
        Info << "  => \033[33mWARNING\033[0m: "
             << nFailed << "/" << nCorrect + nFailed << " tests failed"
             << endl;
    }
}


// Build a simple two-point linear segment table:  y = a + b*x, x in [-1, 1]
void makeLinearSegment(scalar a, scalar b, scalarField& xVals, scalarField& yVals)
{
    xVals.setSize(2);
    yVals.setSize(2);
    xVals[0] = -1.0;  yVals[0] = a - b;
    xVals[1] =  1.0;  yVals[1] = a + b;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//
// Test: homologousPumpModel::evaluateHead — four-quadrant dispatch
//
// Curve definitions (y = a + b*x, all x in [-1, 1]):
//   seg0 (segment 1, omega>0, |q/omega|<=1):  y = 1.0 - 0.5*x  →  h/omega^2
//   seg1 (segment 2, q>0,     |q/omega|>1 ):  y = 0.8 - 0.3*x  →  h/q^2
//   seg2 (segment 3, q<0,     |q/omega|>1 ):  y =-0.2 + 0.4*x  →  h/q^2
//   seg3 (segment 4, omega<0, |q/omega|<=1):  y = 1.0 + 0.5*x  →  h/omega^2
//
int test_homologousSegmentDispatch(const scalar tol)
{
    Info << "Test homologous pump head — segment dispatch with "
         << tol*100 << "% tolerance ... ";

    // Build head tables
    scalarField headX[4];
    scalarField headY[4];
    makeLinearSegment(1.0, -0.5, headX[0], headY[0]);   // seg1: y = 1.0 - 0.5*x
    makeLinearSegment(0.8, -0.3, headX[1], headY[1]);   // seg2: y = 0.8 - 0.3*x
    makeLinearSegment(-0.2, 0.4, headX[2], headY[2]);   // seg3: y =-0.2 + 0.4*x
    makeLinearSegment(1.0,  0.5, headX[3], headY[3]);   // seg4: y = 1.0 + 0.5*x

    // Test cases: {q_norm, omega_norm, expected_h, description}
    // All expected values are computed analytically from the curve definitions.
    struct Case { scalar q; scalar w; scalar h_exp; const char* desc; };

    const Case cases[] =
    {
        // Segment 1 (omega>0, |q/omega|=0.5<=1):
        //   x = q/omega = 0.5/1.0 = 0.5
        //   y = 1.0 - 0.5*0.5 = 0.75
        //   h = 0.75 * omega^2 = 0.75 * 1.0 = 0.75
        { 0.5,  1.0,  0.75,  "seg1: q=0.5, omega=1.0" },

        // Segment 2 (q>0, |q/omega|=2.0>1):
        //   x = omega/q = 0.5/2.0 = 0.25
        //   y = 0.8 - 0.3*0.25 = 0.725
        //   h = 0.725 * q^2 = 0.725 * 4.0 = 2.9
        { 2.0,  0.5,  2.9,   "seg2: q=2.0, omega=0.5" },

        // Segment 3 (q<0, |q/omega|=4.0>1):
        //   x = omega/q = 0.5/(-2.0) = -0.25
        //   y =-0.2 + 0.4*(-0.25) =-0.3
        //   h =-0.3 * q^2 = -0.3 * 4.0 = -1.2
        { -2.0,  0.5, -1.2,  "seg3: q=-2.0, omega=0.5" },

        // Segment 4 (omega<0, |q/omega|=0.5<=1):
        //   x = q/omega = (-0.5)/(-1.0) = 0.5
        //   y = 1.0 + 0.5*0.5 = 1.25
        //   h = 1.25 * omega^2 = 1.25 * 1.0 = 1.25
        { -0.5, -1.0,  1.25,  "seg4: q=-0.5, omega=-1.0" },

        // Zero case: pump stopped
        {  0.0,  0.0,  0.0,   "zero: q=0, omega=0" },
    };
    const int nCases = 5;

    int nFailed = 0;
    int nCorrect = 0;

    for (int i = 0; i < nCases; ++i)
    {
        const scalar h =
            homologousPumpModel::evaluateHead
            (
                headX, headY,
                cases[i].q, cases[i].w
            );

        // For zero case use absolute tolerance instead of relative
        const scalar err =
            (mag(cases[i].h_exp) < SMALL)
            ? mag(h)
            : relativeError(h, cases[i].h_exp);

        if (err > tol)
        {
            Info << endl
                 << "    **** \033[33mWARNING\033[0m ["
                 << cases[i].desc << "]: "
                 << "got h=" << h
                 << " (expected " << cases[i].h_exp
                 << ") -> rel error=" << err;
            nFailed++;
        }
        else
        {
            nCorrect++;
        }
    }

    printSummary(nFailed, nCorrect);
    return nFailed;
}


//
// Test: homologousPumpModel::evaluateHead — FIXED clamping for incomplete tables
//
// The four-quadrant dispatch ensures x = q/omega in [-1,1] for seg1/4 and
// x = omega/q in [-1,1] for seg2/3 *when the table spans [-1,1]*.  If the
// user provides a shorter table, InterpolateTableGF clamps to the endpoint.
//
// Here seg1 table covers only [-0.5, 0.5]:  y = 1.0 - 0.5*x
//   At x=-0.5: y=1.25;  at x=0.5: y=0.75
//
// Queries with x = q/omega outside [-0.5, 0.5] but inside dispatch bound
// (|q/omega| <= 1) should clamp:
//   q= 0.8, omega=1.0: x=0.8  -> clamped to 0.5 -> y=0.75 -> h=0.75*1^2=0.75
//   q=-0.8, omega=1.0: x=-0.8 -> clamped to -0.5 -> y=1.25 -> h=1.25*1^2=1.25
//
int test_homologousClampedBounds(const scalar tol)
{
    Info << "Test homologous pump head — short-table FIXED clamping with "
         << tol*100 << "% tolerance ... ";

    scalarField headX[4];
    scalarField headY[4];

    // seg1 table spans only [-0.5, 0.5]:  y = 1.0 - 0.5*x
    headX[0].setSize(2);  headY[0].setSize(2);
    headX[0][0] = -0.5;   headY[0][0] = 1.25;
    headX[0][1] =  0.5;   headY[0][1] = 0.75;

    // Remaining segments unused; fill with zero
    for (int s = 1; s < 4; ++s)
    {
        makeLinearSegment(0.0, 0.0, headX[s], headY[s]);
    }

    struct Case { scalar q; scalar w; scalar h_exp; const char* desc; };
    const Case cases[] =
    {
        {  0.8, 1.0, 0.75, "clamp upper: x=0.8 -> 0.5, y=0.75" },
        { -0.8, 1.0, 1.25, "clamp lower: x=-0.8 -> -0.5, y=1.25" },
    };
    const int nCases = 2;

    int nFailed = 0;
    int nCorrect = 0;

    for (int i = 0; i < nCases; ++i)
    {
        const scalar h =
            homologousPumpModel::evaluateHead
            (
                headX, headY,
                cases[i].q, cases[i].w
            );
        const scalar err = relativeError(h, cases[i].h_exp);
        if (err > tol)
        {
            Info << endl
                 << "    **** \033[33mWARNING\033[0m ["
                 << cases[i].desc << "]: "
                 << "got h=" << h
                 << " (expected " << cases[i].h_exp
                 << ") -> rel error=" << err;
            nFailed++;
        }
        else
        {
            nCorrect++;
        }
    }

    printSummary(nFailed, nCorrect);
    return nFailed;
}


//
// Test: pumpInertiaModel::integrate — explicit Euler coastdown
//
// Setup: I=10 kg·m², omegaR=100 rad/s, QR=1 m³/s
//        TR=1000 N·m, rhoR=1000 kg/m³
//        Torque curves: all segments return constant table value 1.0
//        Friction: all zero
//        Initial omega=100 rad/s (=omegaR), q_norm=1.0 (=QR), rhoMean=rhoR
//
// With q_norm=1.0 the dispatch resolves as follows:
//   Step 1: omega=100 → omega_norm=1.0, |q/omega|=1.0 ≤ 1 → seg1
//           x=q/omega=1.0; table(1.0)=1.0 (betaOverOmega2); beta=1.0*1.0^2=1.0
//   Step 2+: omega<100 → omega_norm<1, |q/omega|>1 → seg2
//           x=omega/q<1.0; table(x)=1.0 (constant); beta=1.0*q_norm^2=1.0
//
// In all steps: T_hy = 1.0 * 1000 * (1000/1000) = 1000 N·m; T_f = 0
//   delta_omega = -(0.01/10)*1000 = -1.0 rad/s per step
//   → omega after N steps = 100 - N [rad/s]
//
int test_pumpInertiaCoastdown(const scalar tol)
{
    Info << "Test pump inertia coastdown ODE with "
         << tol*100 << "% tolerance ... ";

    IStringStream dictStream
    (
        "{"
        "  inertia       10.0;"
        "  TR            1000.0;"
        "  rhoR          1000.0;"
        "  seg1Torque    ((-1 1.0)(1 1.0));"
        "  seg2Torque    ((-1 1.0)(1 1.0));"
        "  seg3Torque    ((-1 1.0)(1 1.0));"
        "  seg4Torque    ((-1 1.0)(1 1.0));"
        "  frictionCoeffs (0 0 0 0);"
        "}"
    );
    dictionary dict(dictStream);

    const scalar omegaR  = 100.0;   // rad/s
    const scalar QR      = 1.0;     // m3/s
    const scalar rhoMean = 1000.0;  // kg/m3 (= rhoR)
    const scalar dt      = 0.01;    // s

    pumpInertiaModel inertia(dict, omegaR, QR);

    scalar omega = 100.0;
    const int nSteps = 5;
    int nFailed = 0;
    int nCorrect = 0;

    for (int step = 0; step < nSteps; ++step)
    {
        // q_norm=1.0 keeps beta=1.0 regardless of omega (see header comment)
        inertia.integrate(dt, omega, /*q_norm=*/1.0, rhoMean, /*timeIndex=*/step+1);

        const scalar omega_exp = 100.0 - (step + 1) * 1.0;
        const scalar err = relativeError(omega, omega_exp);

        if (err > tol)
        {
            Info << endl
                 << "    **** \033[33mWARNING\033[0m [step " << step+1 << "]: "
                 << "omega=" << omega
                 << " (expected " << omega_exp
                 << ") -> rel error=" << err;
            nFailed++;
        }
        else
        {
            nCorrect++;
        }
    }

    printSummary(nFailed, nCorrect);
    return nFailed;
}


//
// Test: pumpInertiaModel::integrate — once-per-timestep guard
//
// Calling integrate twice with the same timeIndex must not advance omega twice.
//
int test_pumpInertiaTimeGuard()
{
    Info << "Test pump inertia once-per-timestep guard ... ";

    IStringStream dictStream
    (
        "{"
        "  inertia       10.0;"
        "  TR            1000.0;"
        "  rhoR          1000.0;"
        "  seg1Torque    ((-1 1.0)(1 1.0));"
        "  seg2Torque    ((-1 1.0)(1 1.0));"
        "  seg3Torque    ((-1 1.0)(1 1.0));"
        "  seg4Torque    ((-1 1.0)(1 1.0));"
        "  frictionCoeffs (0 0 0 0);"
        "}"
    );
    dictionary dict(dictStream);

    pumpInertiaModel inertia(dict, 100.0, 1.0);

    scalar omega = 100.0;
    const scalar dt = 0.01;

    // Call three times with the SAME timeIndex — omega must only change once
    inertia.integrate(dt, omega, 1.0, 1000.0, /*timeIndex=*/1);
    inertia.integrate(dt, omega, 1.0, 1000.0, /*timeIndex=*/1);
    inertia.integrate(dt, omega, 1.0, 1000.0, /*timeIndex=*/1);

    const scalar omega_exp = 99.0;  // only one integration step
    const int nFailed = (mag(omega - omega_exp) > 1e-10) ? 1 : 0;

    if (nFailed == 0)
    {
        Info << "\033[32m" << "passed" << "\033[0m" << endl << endl;
    }
    else
    {
        Info << endl
             << "  => \033[33mWARNING\033[0m: guard failed — "
             << "omega=" << omega << " (expected " << omega_exp << ")"
             << endl;
    }
    return nFailed;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    if (test_homologousSegmentDispatch(1e-10) >= 1) return 1;
    if (test_homologousClampedBounds(1e-10)   >= 1) return 1;
    if (test_pumpInertiaCoastdown(1e-10)       >= 1) return 1;
    if (test_pumpInertiaTimeGuard()            >= 1) return 1;

    return 0;
}

// ************************************************************************* //
