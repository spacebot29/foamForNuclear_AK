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
    Foam::pumpModel

Description
    Abstract base class for pump models used in pressureJumpAMIFvPatchScalarField.
    Runtime-selectable via the 'type' keyword in the 'pump' sub-dictionary.

    Subclasses implement pumpHead() which returns the pressure rise [Pa]
    contributed by the pump for a given mass flow, mean density, and gravity.

SourceFiles
    pumpModel.C
    newPumpModel.C

\*---------------------------------------------------------------------------*/

#ifndef pumpModel_H
#define pumpModel_H

#include "fvPatch.H"
#include "dictionary.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class pumpModel Declaration
\*---------------------------------------------------------------------------*/

class pumpModel
{
protected:

    const fvPatch& patch_;

public:

    TypeName("pumpModel");

    declareRunTimeSelectionTable
    (
        autoPtr,
        pumpModel,
        dictionary,
        (
            const fvPatch& patch,
            const dictionary& dict
        ),
        (patch, dict)
    );


    // Constructors

        pumpModel(const fvPatch& patch, const dictionary& dict);

        virtual ~pumpModel() = default;


    // Selectors

        static autoPtr<pumpModel> New
        (
            const fvPatch& patch,
            const dictionary& dict
        );


    // Member Functions

        //- Compute and return pressure rise [Pa].
        //  volFlow: total signed volumetric flow through the patch [m3/s]
        //           (gSum of alphaPhi on the owner patch)
        //  rhoMean: mean density at the owner patch [kg/m3]
        //  magG:    gravitational acceleration magnitude [m/s2]
        virtual scalar pumpHead
        (
            scalar volFlow,
            scalar rhoMean,
            scalar magG
        ) = 0;

        //- Advance internal state (speed ODE, speed table lookup, etc.).
        //  Called once per updateCoeffs, after pumpHead.
        virtual void correct(scalar dt) {}

        //- Current pump angular speed [rad/s] (for logging/postprocessing)
        virtual scalar omega() const { return 0; }

        //- Clone
        virtual autoPtr<pumpModel> clone() const = 0;

        //- Write model settings to stream
        virtual void write(Ostream& os) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
