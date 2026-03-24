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
    Pump coastdown ODE integrator (TRACE Eq. 10-20):

        I * dOmega/dt = -(T_hy + T_f)

    This class is purely the ODE — it has no knowledge of trip conditions.
    Trip detection and the tripped latch live in homologousPumpModel.
    integrate() is called only after the pump has been tripped.

Usage
    Configured from the 'inertia' sub-dict inside the 'trip' sub-dict:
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
    \endtable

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

        scalar      I_;
        scalar      TR_;
        scalar      rhoR_;
        scalar      omegaR_;
        scalar      QR_;

        scalarField torqueX_[4];
        scalarField torqueY_[4];

        scalarField frictionCoeffs_;

        // Guard: time index of last integration
        label lastTimeIndex_;


    // Private Member Functions

        static void parseTable
        (
            const dictionary& dict,
            const word& keyword,
            scalarField& xVals,
            scalarField& yVals
        );

        static scalar interpolateCurve
        (
            const scalarField& xVals,
            const scalarField& yVals,
            scalar x
        );

        scalar evaluateBeta(scalar q_norm, scalar omega_norm) const;


public:

    // Constructors

        pumpInertiaModel
        (
            const dictionary& inertiaDict,
            scalar omegaR,
            scalar QR
        );


    // Member Functions

        autoPtr<pumpInertiaModel> clone() const
        {
            return autoPtr<pumpInertiaModel>(new pumpInertiaModel(*this));
        }

        //- Integrate the coastdown ODE one step. omega updated in-place.
        //  Called only after the pump has been tripped.
        void integrate
        (
            scalar dt,
            scalar& omega,
            scalar q_norm,
            scalar rhoMean,
            label timeIndex
        );

        void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
