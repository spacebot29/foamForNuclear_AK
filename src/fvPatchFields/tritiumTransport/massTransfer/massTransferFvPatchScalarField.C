/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2026 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2606                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2026 OpenCFD Ltd.          |
-------------------------------------------------------------------------------
License
    This file is part of GeN-Foam.

    GeN-Foam is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    GeN-Foam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    This offering is not approved or endorsed by the OpenFOAM Foundation nor
    OpenCFD Limited, producer and distributor of the OpenFOAM(R)software via
    www.openfoam.com, and owner of the OPENFOAM(R) and OpenCFD(R) trademarks.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "massTransferFvPatchScalarField.H"
#include "Constant.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::scalarField>
Foam::massTransferFvPatchScalarField::kappa() const
{
    if (!bulkSolubility_)
    {
        return tmp<scalarField>::New(size(), scalar(1));
    }

    const scalarField& T = patch().lookupPatchField<volScalarField>("T");
    const tritiumSolubility solubility(db());

    return bulkSolubility_->K(T)/solubility.K(T);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::massTransferFvPatchScalarField::massTransferFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    h_(0),
    cBulk_(nullptr),
    bulkSolubility_(nullptr),
    bulkSolubilityDict_()
{}


Foam::massTransferFvPatchScalarField::massTransferFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF),
    h_(dict.get<scalar>("h")),
    cBulk_(nullptr),
    bulkSolubility_(nullptr),
    bulkSolubilityDict_(dict.subOrEmptyDict("bulkSolubility"))
{
    if (dict.found("cBulk"))
    {
        cBulk_ = Function1<scalar>::New("cBulk", dict, &db());
    }
    else
    {
        cBulk_.reset(new Function1Types::Constant<scalar>("cBulk", 0));
    }

    if (!bulkSolubilityDict_.empty())
    {
        bulkSolubility_.reset(new tritiumSolubility(bulkSolubilityDict_));
    }

    if (dict.found("value"))
    {
        fvPatchScalarField::operator=(scalarField("value", dict, p.size()));
    }
    else
    {
        fvPatchScalarField::operator=(patchInternalField());
    }

    refValue() = *this;
    refGrad() = Zero;
    valueFraction() = Zero;
}


Foam::massTransferFvPatchScalarField::massTransferFvPatchScalarField
(
    const massTransferFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper),
    h_(ptf.h_),
    cBulk_(ptf.cBulk_.clone()),
    bulkSolubility_(ptf.bulkSolubility_.clone()),
    bulkSolubilityDict_(ptf.bulkSolubilityDict_)
{}


Foam::massTransferFvPatchScalarField::massTransferFvPatchScalarField
(
    const massTransferFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(ptf, iF),
    h_(ptf.h_),
    cBulk_(ptf.cBulk_.clone()),
    bulkSolubility_(ptf.bulkSolubility_.clone()),
    bulkSolubilityDict_(ptf.bulkSolubilityDict_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::massTransferFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const scalarField& D = patch().lookupPatchField<volScalarField>("D");
    const scalar cBulk = cBulk_->value(db().time().timeOutputValue());

    if
    (
        bulkSolubility_
     && bulkSolubility_->exponent() != tritiumSolubility(db()).exponent()
    )
    {
        // Sieverts on one side, Henry on the other: the face is in
        // equilibrium with the bulk at a common pressure. Each face is
        // solved exactly for the current cell value and linearised in it
        const tritiumSolubility solubility(db());
        const scalarField& T = patch().lookupPatchField<volScalarField>("T");
        const scalarField K(solubility.K(T));
        const scalarField Kb(bulkSolubility_->K(T));
        const scalarField CP(patchInternalField());
        const scalarField Gc(D*patch().deltaCoeffs());
        const scalar n = solubility.exponent();

        // Face value Cf + slope (CP' - CP), slope = dCf/dCP
        forAll(*this, facei)
        {
            scalar slope;
            const scalar Cf =
                tritiumSolubility::mixedFace
                (
                    Gc[facei], K[facei], n,
                    h_, Kb[facei],
                    CP[facei], cBulk,
                    slope
                );

            valueFraction()[facei] = 1 - slope;
            refValue()[facei] = Cf;
            refGrad()[facei] = patch().deltaCoeffs()[facei]*(Cf - CP[facei]);
        }

        mixedFvPatchScalarField::updateCoeffs();
        return;
    }

    // Balance D (Ccell - C) deltaCoeff = h (kappa C - cBulk) on each face
    const scalarField k(kappa());

    valueFraction() = h_*k/(D*patch().deltaCoeffs() + h_*k);
    refValue() = cBulk/k;
    refGrad() = Zero;

    mixedFvPatchScalarField::updateCoeffs();
}


void Foam::massTransferFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    os.writeEntry("h", h_);
    cBulk_->writeData(os);

    if (bulkSolubility_)
    {
        os.writeEntry("bulkSolubility", bulkSolubilityDict_);
    }

    fvPatchScalarField::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        massTransferFvPatchScalarField
    );
}

// ************************************************************************* //
