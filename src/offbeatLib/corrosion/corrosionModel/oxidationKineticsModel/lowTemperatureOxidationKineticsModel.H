/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2025 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::lowTemperatureOxidationKineticsModel

Description
    Base class for the low-temperature (normal operation) oxidation kinetics
    models. Above the upper limit of the low-temperature correlation, the
    high-temperature model given by the keyword `highT` is also evaluated
    and the larger oxide thickness is kept.

    \par Documentation
        See lowTemperatureOxidationKineticsModel.yaml for full options
        reference.

SourceFiles
    lowTemperatureOxidationKineticsModel.C

\*---------------------------------------------------------------------------*/

#ifndef lowTemperatureOxidationKineticsModel_H
#define lowTemperatureOxidationKineticsModel_H

#include "oxidationKineticsModel.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class lowTemperatureOxidationKineticsModel Declaration
\*---------------------------------------------------------------------------*/

class lowTemperatureOxidationKineticsModel
:
    public oxidationKineticsModel
{
    // Private data

        //- High temperature oxidation model
        autoPtr<oxidationKineticsModel> highT_;

public:

    //- Runtime type information
    TypeName("lowTemperatureOxidationKineticsModel");

    // Constructors

        //- Construct from dictionary
        lowTemperatureOxidationKineticsModel
        (
            const dictionary& dict
        );

    //- Destructor
    virtual ~lowTemperatureOxidationKineticsModel();

    // Member Functions

        //- Correct the oxide layer thickness [m] on all faces of a patch,
        //  switching to the high temperature model above upperLimit()
        virtual void correctOxideThickness
        (
            scalarField& S,
            const scalarField& S0,
            const scalarField& Ti,
            const scalarField& Tb,
            const scalarField& q,
            const scalarField& phi,
            const scalar dt
        ) const;

        using oxidationKineticsModel::correctOxideThickness;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
