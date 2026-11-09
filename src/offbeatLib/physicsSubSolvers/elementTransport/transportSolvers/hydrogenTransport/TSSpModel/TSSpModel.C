/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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

#include "TSSpModel.H"
#include "addToRunTimeSelectionTable.H"
#include "globalFieldLists.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(TSSpModel, 0);
    defineRunTimeSelectionTable(TSSpModel, dictionary);
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::TSSpModel::TSSpModel
(
    const fvMesh& mesh,   
    const materials& mat,
    const dictionary& lawDict
)
:
    mesh_(mesh),
    mat_(mat),
    lawDict_(lawDict),
    TSSp_(createOrLookup<scalar>(mesh, "TSSp", dimless))
{
}

// * * * * * * * * * * * * * * * * Selectors  * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::TSSpModel>
Foam::TSSpModel::New
(
    const fvMesh& mesh,
    const materials& mat,
    const dictionary& lawDict
)
{
    // Default type
    word modelName("Bison");

    // Model dict
    dictionary modelDict(lawDict.subOrEmptyDict("TSSp"));

    if (lawDict.found("TSSpModel"))
    {
        lawDict.lookup("TSSpModel") >> modelName;

        // Old type names carry the family prefix
        if (modelName.substr(0, 4) == "TSSp")
        {
            modelName = modelName.substr(4);
        }

        // Coefficients are read from the parent dict
        modelDict = lawDict;

        WarningIn("TSSpModel::New(const fvMesh&, const materials&, const dictionary&)")
            << "Keyword 'TSSpModel' is deprecated. "
            << "Please create a 'TSSp' dictionary instead, where the "
            << "typeName of the model is expressed via a keyword 'type' "
            << "(e.g. type " << modelName << ";)." << nl << endl;
    }
    else if (lawDict.found("TSSp"))
    {
        modelName = modelDict.lookupOrDefault<word>("type", modelName);
    }
    else
    {
        modelDict = lawDict;
    }

    auto cstrIter
        = dictionaryConstructorTablePtr_->find(modelName);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorIn("TSSpModel::New(const fvMesh&, const materials&, const dictionary&)")
            << "Unknown TSSp type "
            << modelName << nl << nl
            << "Valid types are:" << endl
            << dictionaryConstructorTablePtr_->toc()
            << exit(FatalError);
    }

    Info<< tab << tab << "Selecting TSSp type " << modelName << endl;

    return autoPtr<TSSpModel>(cstrIter()(mesh, mat, modelDict));
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::TSSpModel::~TSSpModel()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

// ************************************************************************* //


