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
    Foam::oxidationKineticsModel

Description
    Base class for the oxide growth kinetics of the oxideLayer corrosion
    model, selected with the keyword `kinetics` of the patch dictionary,
    either as a word (`kinetics EpriKwuCe;`) or as a dictionary with the
    keyword `type` when the model has inputs. The model also gives the
    Pilling-Bedworth ratio of the oxidised metal.

SourceFiles
    oxidationKineticsModel.C

\*---------------------------------------------------------------------------*/

#ifndef oxidationKineticsModel_H
#define oxidationKineticsModel_H

#include "runTimeSelectionTables.H"
#include "primitiveFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class oxidationKineticsModel Declaration
\*---------------------------------------------------------------------------*/

class oxidationKineticsModel
{
    // Private Member Functions

        //- Model name of the deprecated hyphenated form (e.g. "Baker-Just")
        static word convertOldName(const word& oldName);

public:

    //- Runtime type information
    TypeName("oxidationKineticsModel");

    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            oxidationKineticsModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );

    // Constructors

        //- Construct from dictionary
        oxidationKineticsModel
        (
            const dictionary& dict
        );

    // Selectors

        //- Select the model given by the keyword `kinetics` of dict
        static autoPtr<oxidationKineticsModel> New
        (
            const dictionary& dict
        );

        //- Select by type name with the model inputs in dict
        static autoPtr<oxidationKineticsModel> New
        (
            const word& type,
            const dictionary& dict
        );

    //- Destructor
    virtual ~oxidationKineticsModel();

    // Member Functions

        //- Upper temperature limit of the correlation [K]
        virtual scalar upperLimit() const
        {
            return GREAT;
        }

        //- Pilling-Bedworth ratio, oxide over consumed metal volume
        //  (Zircaloy for all current models)
        virtual scalar PillingBedworthRatio() const
        {
            return 1.56;
        }

        //- Correct the oxide layer thickness [m] in one face from the old
        //  thickness S0, interface and outer temperatures Ti, Tb [K], oxide
        //  heat flux q [W/m2] and fast flux phi over the time step dt [s]
        virtual void correctOxideThickness
        (
            scalar& S,
            const scalar S0,
            const scalar Ti,
            const scalar Tb,
            const scalar q,
            const scalar phi,
            const scalar dt
        ) const = 0;

        //- Correct the oxide layer thickness [m] on all faces of a patch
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
