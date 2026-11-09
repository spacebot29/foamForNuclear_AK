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
    Foam::noOxidationKineticsModel

Description
    Oxidation kinetics without growth: the oxide keeps the thickness read
    from the start time, e.g. for a pre-oxidised rod.

    \par Documentation
        See noOxidationKineticsModel.yaml for full options reference.

SourceFiles
    noOxidationKineticsModel.C

\mainauthor
    A. Scolaro - PSI

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef noOxidationKineticsModel_H
#define noOxidationKineticsModel_H

#include "oxidationKineticsModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class noOxidationKineticsModel Declaration
\*---------------------------------------------------------------------------*/

class noOxidationKineticsModel
:
    public oxidationKineticsModel
{
public:

    //- Runtime type information
    TypeName("none");

    // Constructors

        //- Construct from dictionary
        noOxidationKineticsModel
        (
            const dictionary& dict
        );

    //- Destructor
    ~noOxidationKineticsModel();


    // Member Functions

        //- Keep the old oxide layer thickness [m] in one face
        virtual void correctOxideThickness
        (
            scalar& S,
            const scalar S0,
            const scalar Ti,
            const scalar Tb,
            const scalar q,
            const scalar phi,
            const scalar dt
        ) const
        {
            S = S0;
        }

        //- Keep the old oxide layer thickness [m]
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
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
