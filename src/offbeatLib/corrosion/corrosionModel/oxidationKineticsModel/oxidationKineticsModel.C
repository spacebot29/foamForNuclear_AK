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

#include "oxidationKineticsModel.H"
#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

defineTypeNameAndDebug(oxidationKineticsModel, 0);
defineRunTimeSelectionTable(oxidationKineticsModel, dictionary);


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

word oxidationKineticsModel::convertOldName(const word& oldName)
{
    static const char* names[7][2] =
    {
        {"EPRI-KWU-CE", "EpriKwuCe"},
        {"EPRI-SLI", "EpriSli"},
        {"MATPRO-CORROS-PWR", "MatproCorrosPwr"},
        {"MATPRO-CORROS-BWR", "MatproCorrosBwr"},
        {"Baker-Just", "BakerJust"},
        {"Cathcart-Pawel-Prater-Courtright", "CathcartPawelPraterCourtright"},
        {"Leistikov-Prater-Courtright", "LeistikovPraterCourtright"}
    };

    for (label i = 0; i < 7; i++)
    {
        if (oldName == names[i][0])
        {
            return names[i][1];
        }
    }

    return oldName;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

oxidationKineticsModel::oxidationKineticsModel
(
    const dictionary& dict
)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

oxidationKineticsModel::~oxidationKineticsModel()
{}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

autoPtr<oxidationKineticsModel>
oxidationKineticsModel::New
(
    const dictionary& dict
)
{
    word type;
    dictionary modelDict;

    if (dict.isDict("kinetics"))
    {
        modelDict = dict.subDict("kinetics");
        type = modelDict.get<word>("type");
    }
    else if (dict.found("kinetics"))
    {
        type = dict.get<word>("kinetics");
    }
    else
    {
        // Deprecated forms: oxidationKinetics { type "<lowT>|<highT>"; } or
        // oxidationKineticsModel "<lowT>|<highT>";
        string oldType;

        if (dict.isDict("oxidationKinetics"))
        {
            modelDict = dict.subDict("oxidationKinetics");
            oldType = modelDict.get<string>("type");
        }
        else
        {
            oldType = dict.get<string>("oxidationKineticsModel");
            modelDict = dict;
        }

        const string::size_type pos = oldType.find('|');
        type = convertOldName(oldType.substr(0, pos));

        if (pos != string::npos)
        {
            modelDict.set("highT", convertOldName(oldType.substr(pos + 1)));
        }

        string newInput("kinetics { type " + type);

        if (modelDict.found("highT"))
        {
            newInput += "; highT " + modelDict.get<word>("highT");
        }

        newInput += "; }";

        WarningInFunction
            << "Oxidation kinetics \"" << oldType.c_str() << "\" given with a "
            << "deprecated keyword. Use instead" << nl
            << "    " << newInput.c_str() << nl << endl;
    }

    return New(type, modelDict);
}


autoPtr<oxidationKineticsModel>
oxidationKineticsModel::New
(
    const word& type,
    const dictionary& dict
)
{
    Info << "Selecting oxidationKineticsModel: " << type << endl;

    auto cstrIter
        = dictionaryConstructorTablePtr_->find(type);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalErrorInFunction()
            << "Unknown oxidationKineticsModel type "
            << type << nl << nl
            << "Valid types are:" << nl
            << dictionaryConstructorTablePtr_->sortedToc() << endl
            << exit(FatalError);
    }

    return autoPtr<oxidationKineticsModel>(cstrIter()(dict));
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void oxidationKineticsModel::correctOxideThickness
(
    scalarField& S,
    const scalarField& S0,
    const scalarField& Ti,
    const scalarField& Tb,
    const scalarField& q,
    const scalarField& phi,
    const scalar dt
) const
{
    forAll(S, i)
    {
        correctOxideThickness(S[i], S0[i], Ti[i], Tb[i], q[i], phi[i], dt);
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
