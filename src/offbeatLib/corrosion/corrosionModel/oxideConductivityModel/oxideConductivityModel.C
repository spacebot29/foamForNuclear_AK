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
\*---------------------------------------------------------------------------*/

#include "oxideConductivityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

defineTypeNameAndDebug(oxideConductivityModel, 0);
defineRunTimeSelectionTable(oxideConductivityModel, dictionary);

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

oxideConductivityModel::oxideConductivityModel
(
    const dictionary& dict
)
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

oxideConductivityModel::~oxideConductivityModel()
{}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

autoPtr<oxideConductivityModel>
oxideConductivityModel::New
(
    const dictionary& dict
)
{
    word type("Kingery");
    dictionary modelDict;

    if (dict.isDict("oxideConductivity"))
    {
        modelDict = dict.subDict("oxideConductivity");
        type = modelDict.lookupOrDefault<word>("type", type);
    }
    else if (dict.found("oxideConductivity"))
    {
        type = dict.get<word>("oxideConductivity");
    }

    Info << "Selecting oxideConductivityModel: " << type << endl;

    auto cstrIter
        = dictionaryConstructorTablePtr_->find(type);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorInFunction()
            << "Unknown oxideConductivityModel type "
            << type << nl << nl
            << "Valid types are:" << nl
            << dictionaryConstructorTablePtr_->sortedToc() << endl
            << exit(FatalError);
    }

    return autoPtr<oxideConductivityModel>(cstrIter()(modelDict));
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
