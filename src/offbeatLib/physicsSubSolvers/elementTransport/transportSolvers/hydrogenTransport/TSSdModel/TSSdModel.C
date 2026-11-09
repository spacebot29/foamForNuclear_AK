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

#include "TSSdModel.H"
#include "addToRunTimeSelectionTable.H"
#include "globalFieldLists.H"
#include "materials.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(TSSdModel, 0);
    defineRunTimeSelectionTable(TSSdModel, dictionary);
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::TSSdModel::TSSdModel
(
    const fvMesh& mesh,
    const materials& mat,
    const dictionary& lawDict
)
:
    mesh_(mesh),
    mat_(mat),
    lawDict_(lawDict),
    TSSd_(createOrLookup<scalar>(mesh, "TSSd", dimless))//,
    //TSSd0(0)
{
}

// * * * * * * * * * * * * * * * * Selectors  * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::TSSdModel>
Foam::TSSdModel::New
(
    const fvMesh& mesh,
    const materials& mat,
    const dictionary& lawDict
)
{
    // Default type
    word modelName("Bison");

    // Model dict
    dictionary modelDict(lawDict.subOrEmptyDict("TSSd"));

    if (lawDict.found("TSSdModel"))
    {
        lawDict.lookup("TSSdModel") >> modelName;

        // Old type names carry the family prefix
        if (modelName.substr(0, 4) == "TSSd")
        {
            modelName = modelName.substr(4);
        }

        // Coefficients are read from the parent dict
        modelDict = lawDict;

        WarningIn("TSSdModel::New(const fvMesh&, const materials&, const dictionary&)")
            << "Keyword 'TSSdModel' is deprecated. "
            << "Please create a 'TSSd' dictionary instead, where the "
            << "typeName of the model is expressed via a keyword 'type' "
            << "(e.g. type " << modelName << ";)." << nl << endl;
    }
    else if (lawDict.found("TSSd"))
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
        FatalErrorIn("TSSdModel::New(const fvMesh&, const materials&, const dictionary&)")
            << "Unknown TSSd type "
            << modelName << nl << nl
            << "Valid types are:" << endl
            << dictionaryConstructorTablePtr_->toc()
            << exit(FatalError);
    }

    Info<< tab << tab << "Selecting TSSd type " << modelName << endl;

    return autoPtr<TSSdModel>(cstrIter()(mesh, mat, modelDict));
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::TSSdModel::~TSSdModel()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::TSSdModel::dissolutionTemperature(const scalar C) const
{
    // Secant method on ln(TSSd) versus 1/T: exact in one step for an
    // Arrhenius law
    scalar x0 = 1.0/300.0;
    scalar x1 = 1.0/600.0;
    scalar f0 = log(TSSd(1.0/x0)/C);
    scalar f1 = log(TSSd(1.0/x1)/C);

    for (label iter = 0; iter < 20; iter++)
    {
        if (mag(f1 - f0) < VSMALL)
        {
            break;
        }

        const scalar x2 = x1 - f1*(x1 - x0)/(f1 - f0);

        x0 = x1;
        f0 = f1;
        x1 = x2;
        f1 = log(TSSd(1.0/x1)/C);

        if (mag(f1) < 1e-10)
        {
            break;
        }
    }

    return 1.0/x1;
}


// ************************************************************************* //


