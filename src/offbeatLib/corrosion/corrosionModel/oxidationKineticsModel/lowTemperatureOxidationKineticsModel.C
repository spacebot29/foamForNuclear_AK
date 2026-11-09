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

#include "lowTemperatureOxidationKineticsModel.H"
#include "noOxidationKineticsModel.H"
#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

defineTypeNameAndDebug(lowTemperatureOxidationKineticsModel, 0);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

lowTemperatureOxidationKineticsModel::lowTemperatureOxidationKineticsModel
(
    const dictionary& dict
)
:
    oxidationKineticsModel(dict),
    highT_()
{
    const word highTName
    (
        dict.lookupOrDefault<word>("highT", "CathcartPawelPraterCourtright")
    );

    Info<< "High-temperature oxidation kinetics (highT): " << highTName
        << endl;

    // Without highT, so that a low-temperature model given by mistake does
    // not select itself again
    dictionary highTDict(dict);
    highTDict.remove("highT");

    highT_ = oxidationKineticsModel::New(highTName, highTDict);

    if
    (
        isA<lowTemperatureOxidationKineticsModel>(highT_())
     || isA<noOxidationKineticsModel>(highT_())
    )
    {
        FatalIOErrorInFunction(dict)
            << "highT " << highTName << " is not a high-temperature model."
            << " Valid: BakerJust CathcartPawelPraterCourtright"
            << " LeistikovPraterCourtright"
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

lowTemperatureOxidationKineticsModel::~lowTemperatureOxidationKineticsModel()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void lowTemperatureOxidationKineticsModel::correctOxideThickness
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
    const scalar TLim = upperLimit();

    forAll(S, i)
    {
        if (Ti[i] < TLim)
        {
            // Normal operating conditions
            correctOxideThickness
            (
                S[i], S0[i], Ti[i], Tb[i], q[i], phi[i], dt
            );
        }
        else
        {
            scalar sLo = S[i];
            scalar sHi = S[i];

            // Low temperature model capped at its upper limit
            correctOxideThickness
            (
                sLo, S0[i], TLim, min(Tb[i], TLim), q[i], phi[i], dt
            );

            // High temperature model
            highT_->correctOxideThickness
            (
                sHi, S0[i], Ti[i], Tb[i], q[i], phi[i], dt
            );

            S[i] = max(sLo, sHi);
        }
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
