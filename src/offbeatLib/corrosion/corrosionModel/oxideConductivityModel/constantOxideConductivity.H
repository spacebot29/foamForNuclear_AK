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
    Foam::constantOxideConductivity

Description
    Constant oxide thermal conductivity given by the user.

    \par Documentation
        See constantOxideConductivity.yaml for full options reference.

SourceFiles
    constantOxideConductivity.C

\mainauthor
    A. Scolaro - PSI

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef constantOxideConductivity_H
#define constantOxideConductivity_H

#include "oxideConductivityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class constantOxideConductivity Declaration
\*---------------------------------------------------------------------------*/

class constantOxideConductivity
:
    public oxideConductivityModel
{
    // Private data

        //- Oxide thermal conductivity [W/m/K]
        const scalar k_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        constantOxideConductivity(const constantOxideConductivity&);

        //- Disallow default bitwise assignment
        void operator=(const constantOxideConductivity&);

public:

    //- Runtime type information
    TypeName("constant");

    // Constructors

        //- Construct from dictionary
        constantOxideConductivity(const dictionary& dict);

    //- Destructor
    virtual ~constantOxideConductivity();


    // Member Functions

        //- Oxide thermal conductivity [W/m/K] at temperature T [K]
        virtual scalar k(const scalar T) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
