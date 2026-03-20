/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2506                                                  |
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

Class
    Foam::pumpInertiaModel

Description
    Optional sub-object of homologousPumpModel that integrates the pump
    angular velocity using a torque balance (TRACE Eq. 10-20):

        I * dOmega/dt = -(T_hy + T_f)

    The hydraulic torque T_hy is obtained from four-quadrant homologous torque
    curves (same segment dispatch as the head curves):

        Segments 1 & 4 (|q/omega| <= 1): beta/omega^2 = f(q/omega)
        Segments 2 & 3 (|q/omega| >  1): beta/q^2     = f(omega/q)

    where beta = T_hy / T_R is the dimensionless hydraulic torque and
    T_R is the rated torque.

    The friction torque follows TRACE Eq. 10-21:

        T_f = sign(Omega)*C0 + C1*(Omega/OmegaR)
            + C2*(Omega*|Omega|/OmegaR^2) + C3*(Omega^3/OmegaR^3)

    Integration is explicit Euler and is guarded to execute exactly once per
    time step, even when updateCoeffs is called multiple times per step.

Usage
    \table
        Property      | Description                              | Required
        inertia       | moment of inertia [kg·m2]                | yes
        TR            | rated hydraulic torque [N·m]             | yes
        rhoR          | rated density [kg/m3]                    | yes
        seg1Torque    | table: (x y) pairs for segment 1        | yes
        seg2Torque    | table: (x y) pairs for segment 2        | yes
        seg3Torque    | table: (x y) pairs for segment 3        | yes
        seg4Torque    | table: (x y) pairs for segment 4        | yes
        frictionCoeffs| (C0 C1 C2 C3) [N·m]                    | yes
        tripTime      | simulation time of pump trip [s]         | no (default 0)
    \endtable

    Example (inside the homologous pump 'inertia' sub-dict):
    \verbatim
    inertia
    {
        inertia         50.0;
        TR              200.0;
        rhoR            700.0;
        seg1Torque      ((-1.0 0.8)(0.0 1.0)(1.0 0.9));
        seg2Torque      ((-1.0 0.7)(0.0 0.6)(1.0 0.5));
        seg3Torque      ((-1.0 0.5)(0.0 0.6)(1.0 0.7));
        seg4Torque      ((-1.0 0.9)(0.0 1.0)(1.0 0.8));
        frictionCoeffs  (10.0 5.0 2.0 0.0);
    }
    \endverbatim

SourceFiles
    pumpInertiaModel.C

\*---------------------------------------------------------------------------*/

#ifndef pumpInertiaModel_H
#define pumpInertiaModel_H

#include "dictionary.H"
#include "scalarField.H"
#include "Tuple2.H"
#include "label.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class pumpInertiaModel Declaration
\*---------------------------------------------------------------------------*/

class pumpInertiaModel
{
    // Private data

        scalar      I_;         // moment of inertia [kg·m2]
        scalar      TR_;        // rated torque [N·m]
        scalar      rhoR_;      // rated density [kg/m3]
        scalar      omegaR_;    // rated speed [rad/s] (copied from parent)
        scalar      QR_;        // rated volumetric flow [m3/s] (copied from parent)

        // Homologous torque tables [4 segments]:
        //   seg 1 & 4: x = q/omega, y = beta/omega^2
        //   seg 2 & 3: x = omega/q, y = beta/q^2
        scalarField torqueX_[4];
        scalarField torqueY_[4];

        // Friction torque polynomial coefficients C0..C3 [N·m]
        scalarField frictionCoeffs_;

        // Trip time: ODE integrates only for t >= tripTime_ [s]
        scalar tripTime_;

        // Guard: time index of last integration
        label lastTimeIndex_;


    // Private Member Functions

        //- Parse a table entry "(x0 y0)(x1 y1)..." into separate x/y fields
        static void parseTable
        (
            const dictionary& dict,
            const word& keyword,
            scalarField& xVals,
            scalarField& yVals
        );

        //- Interpolate a homologous curve at abscissa x (LINEAR + FIXED bounds)
        static scalar interpolateCurve
        (
            const scalarField& xVals,
            const scalarField& yVals,
            scalar x
        );

        //- Evaluate dimensionless torque beta for given q and omega (normalised)
        scalar evaluateBeta
        (
            scalar q_norm,
            scalar omega_norm
        ) const;

public:

    // Constructors

        pumpInertiaModel
        (
            const dictionary& dict,
            scalar omegaR,
            scalar QR
        );


    // Member Functions

        //- Clone (for autoPtr copy semantics)
        autoPtr<pumpInertiaModel> clone() const
        {
            return autoPtr<pumpInertiaModel>(new pumpInertiaModel(*this));
        }

        //- Integrate ODE one step. omega is updated in-place.
        //  t:         current simulation time [s]
        //  timeIndex: current solver time index (used to skip re-integration
        //  within the same time step when updateCoeffs is called multiple times)
        void integrate
        (
            scalar t,
            scalar dt,
            scalar& omega,
            scalar q_norm,
            scalar rhoMean,
            label timeIndex
        );

        //- Write settings to stream
        void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
