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

#include "thermalExpansionMatproUO2.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(thermalExpansionMatproUO2, 0);
    addToRunTimeSelectionTable
    (
        thermalExpansionModel,
        thermalExpansionMatproUO2,
        dictionary
    );
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::thermalExpansionMatproUO2::thermalExpansionMatproUO2
(
    const fvMesh& mesh,
    const dictionary& dict,
    const dictionary& baseDict,
    const word defaultModel
)
:
    thermalExpansionModel(mesh, dict, baseDict, defaultModel),
    par1_(-4.972e-4),
    par2_( 7.107e-6),
    par3_( 2.581e-9),
    par4_( 1.140e-13)
{
    if((dict.found("thermalExpansion")) || (dict.dictName() == "thermalExpansion"))
    {
        const dictionary& thermalExpansionDict = dict.found("thermalExpansion")?
        dict.subDict("thermalExpansion"):
        dict;

        par1_ = thermalExpansionDict.lookupOrDefault<scalar>("par1", -4.972e-4);
        par2_ = thermalExpansionDict.lookupOrDefault<scalar>("par2",  7.107e-6);
        par3_ = thermalExpansionDict.lookupOrDefault<scalar>("par3",  2.581e-9);
        par4_ = thermalExpansionDict.lookupOrDefault<scalar>("par4",  1.140e-13);
    }
}
// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::thermalExpansionMatproUO2::~thermalExpansionMatproUO2()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //
void Foam::thermalExpansionMatproUO2::correct
(
    symmTensorField& sf,
    const scalarField& T,
    const labelList& addr
)
const
{
    // Correlation is evaluated in degC (matches the UO2 branch of
    // thermalExpansionMatproUPuO2, both sourced from Matprov11)
    const scalar Tref = Tref_ - 273.15;
    const symmTensor referenceValue =
        (par1_ + par2_*Tref + par3_*pow(Tref,2) + par4_*pow(Tref,3))*I;

    forAll(addr, i)
    {
        const label cellI = addr[i];

        const scalar Ti = T[cellI] - 273.15;

        symmTensor nominalValue =
        (par1_ + par2_*Ti + par3_*pow(Ti,2) + par4_*pow(Ti,3))*I - referenceValue;

        // NOTE: avoids instabilities when trying to simulate a material at
        // constant temperature equal to Tref
        if
        (
            mag(nominalValue.xx()) < 1e-7 &&
            mag(nominalValue.yy()) < 1e-7 &&
            mag(nominalValue.zz()) < 1e-7
        )
        {
            nominalValue *= 0;
        }

        sf[cellI] = nominalValue;

    }
}

// ************************************************************************* //
