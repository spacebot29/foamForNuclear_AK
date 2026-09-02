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

#include "densificationEscore.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(densificationEscore, 0);
    addToRunTimeSelectionTable(densificationModel, densificationEscore, dictionary);

    const char* densificationEscore::group_ =
        ("behavioralModels::densification::UO2Escore");

    defineParameter(densificationEscore, F_epsilonDensification_,
        "F_epsilonDensification", (dimless), 1.0);

    defineParameter(densificationEscore, delta_epsilonDensification_,
        "delta_epsilonDensification", (dimless), 0.0);
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::densificationEscore::densificationEscore
(
    const fvMesh& mesh,
    const dictionary& dict,
    const dictionary& baseDict
)
:
    densificationModel(mesh, dict, baseDict),
    burnupName_(dict.lookupOrDefault<word>("burnupName", "Bu" )),
    Bu_(nullptr),
    maxDensityChange_(readScalar(dict.lookup("maxDensityChange"))),
    densificationBurnup_(readScalar(dict.lookup("densificationBurnup"))),
    temperatureDependent_(dict.lookupOrDefault<Switch>("temperatureDependent", true))
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::densificationEscore::~densificationEscore()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::densificationEscore::correct
(
    const scalarField& T,
    const labelList& addr
)
{
    // Check which F and delta should be used
    const dimensionedScalar& F =
    isInUserParameters(this->group(), "F_epsilonDensification") ?
    this->F_epsilonDensification() :
    densificationModel::F_epsilonDensification();

    const dimensionedScalar& delta =
    isInUserParameters(this->group(), "delta_epsilonDensification") ?
    this->delta_epsilonDensification() :
    densificationModel::delta_epsilonDensification();

    if(Bu_ == nullptr)
    {
        Bu_ = &mesh_.lookupObject<volScalarField>(burnupName_);
    }

    const scalarField& BuNew = Bu_->internalField();
    const scalarField& BuOld = Bu_->oldTime().internalField();

    const scalarField oldTimeDensification_ =
    epsilonDensification_.oldTime().internalField();

    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];

        // Convert burnup to MWd/MTU (uranium-metal basis); OFFBEAT's Bu is
        // natively MWd/MTU(oxide) -- same oxide->U mass-basis factor used by
        // relocationEscore/relocationFrapcon.
        const scalar Bui = BuNew[cellI]/0.881;
        const scalar BuiOld = BuOld[cellI]/0.881;
        const scalar deltaBu = Bui - BuiOld;

        // Isotherm parameter C (eq. 5-23/5-24), local temperature in degC
        scalar C = 1.0;
        if(temperatureDependent_)
        {
            const scalar TfC = T[cellI] - 273.15;
            if(TfC < 750.0)
            {
                C = 7.2 - 4.3*(TfC - 25.0)/500.0;
            }
        }

        // Recover the volumetric change (dV/V0)_D [%] from the previous
        // step. The registered epsilonDensification_ field stores
        // FRACTIONAL LINEAR strain (see conductivityMatproUO2/NfirUO2's
        // "volumeCorr += 3*epsilonDensification"), while deltaRhoD/eq. 5-22
        // are expressed as %-volumetric change -- hence the factor 300
        // (100 for %->fraction, 3 for volumetric->linear strain).
        const scalar yOld = 300.0*oldTimeDensification_[cellI];

        // Re-anchor eq. 5-22's isotherm curve at yOld and step forward by
        // deltaBu on the *current* curve (see class doc for derivation).
        // Reduces to eq. 5-22 evaluated at the cumulative burnup when C has
        // not changed since the previous step.
        const scalar yNew =
        (yOld + maxDensityChange_)
       *exp(deltaBu*log(0.01)/(C*densificationBurnup_))
        - maxDensityChange_;

        scalar nominalValue = yNew/300.0;

        // Perturb epsilon densification for sensitivity analysis
        nominalValue = nominalValue*F.value() + delta.value();

        scalarField& densificationI = epsilonDensification_.ref();

        //- Densification is monotonic (no recovery); the recursive update
        //  above already guarantees yNew <= yOld for deltaBu >= 0, this is
        //  only a defensive floor matching UO2Frapcon's convention.
        densificationI[cellI] = min(nominalValue, oldTimeDensification_[cellI]);
    }
}

// ************************************************************************* //
