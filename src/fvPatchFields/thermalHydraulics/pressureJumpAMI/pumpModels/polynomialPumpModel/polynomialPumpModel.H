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
    Foam::polynomialPumpModel

Description
    Pump model based on a polynomial characteristic curve in mass flow rate.
    The pressure rise is:

        deltaP = (a0 + a1*mdot + a2*mdot^2 + ...) * rho * |g|

    where mdot is the total signed mass flow through the patch.

    Optionally, a time-dependent speed table can be supplied. Speed corrections
    are applied via the affinity laws: coefficient[i] *= (N/N_nominal)^(2-i).

    This model is the backward-compatible equivalent of the original pumpCoeffs
    keyword in pressureJumpAMIFvPatchScalarField.

Usage
    \table
        Property      | Description                          | Required | Default
        type          | polynomial                            | yes      |
        coeffs        | polynomial coefficients (a0 a1 ...)  | yes      |
        speedTable    | pump speed vs time table              | no       |
        nominalSpeed  | speed at which coeffs are defined    | if speedTable |
    \endtable

    Example:
    \verbatim
    pump
    {
        type        polynomial;
        coeffs      (1.2e4 -800 15);
        speedTable  table ((0 1500)(10 800)(20 0));
        nominalSpeed 1500;
    }
    \endverbatim

SourceFiles
    polynomialPumpModel.C

\*---------------------------------------------------------------------------*/

#ifndef polynomialPumpModel_H
#define polynomialPumpModel_H

#include "pumpModel.H"
#include "Function1.H"
#include "scalarList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class polynomialPumpModel Declaration
\*---------------------------------------------------------------------------*/

class polynomialPumpModel
:
    public pumpModel
{
    // Private data

        scalarList                  coeffs_;
        autoPtr<Function1<scalar>>  speedTable_;
        scalar                      nominalSpeed_;

public:

    TypeName("polynomial");


    // Constructors

        polynomialPumpModel
        (
            const fvPatch& patch,
            const dictionary& dict
        );

        virtual ~polynomialPumpModel() = default;


    // Member Functions

        virtual autoPtr<pumpModel> clone() const
        {
            return autoPtr<pumpModel>(new polynomialPumpModel(*this));
        }

        virtual scalar pumpHead
        (
            scalar volFlow,
            scalar rhoMean,
            scalar magG
        );

        virtual scalar omega() const { return nominalSpeed_; }

        virtual void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
