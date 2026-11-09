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
    Foam::oxideConductivityModel

Description
    Base class for the thermal conductivity of the waterside oxide layer.
    The model is selected with the keyword `oxideConductivity` of the
    oxideLayer corrosion model, as a word or as a dictionary with the keyword
    `type` (default `Kingery`).

SourceFiles
    oxideConductivityModel.C

\mainauthor
    A. Scolaro - PSI

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef oxideConductivityModel_H
#define oxideConductivityModel_H

#include "runTimeSelectionTables.H"
#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class oxideConductivityModel Declaration
\*---------------------------------------------------------------------------*/

class oxideConductivityModel
{
    // Private Member Functions

        //- Disallow default bitwise copy construct
        oxideConductivityModel(const oxideConductivityModel&);

        //- Disallow default bitwise assignment
        void operator=(const oxideConductivityModel&);

public:

    //- Runtime type information
    TypeName("oxideConductivityModel");

    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            oxideConductivityModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );

    // Constructors

        //- Construct from dictionary
        oxideConductivityModel(const dictionary& dict);

    // Selectors

        //- Select the model given by the keyword `oxideConductivity` of
        //  dict, a word or a dictionary with `type` (default Kingery)
        static autoPtr<oxideConductivityModel> New(const dictionary& dict);

    //- Destructor
    virtual ~oxideConductivityModel();


    // Member Functions

        //- Oxide thermal conductivity [W/m/K] at temperature T [K]
        virtual scalar k(const scalar T) const = 0;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
