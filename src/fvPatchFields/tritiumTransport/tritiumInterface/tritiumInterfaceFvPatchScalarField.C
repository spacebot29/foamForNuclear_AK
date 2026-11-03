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

#include "tritiumInterfaceFvPatchScalarField.H"
#include "tritiumSolubility.H"
#include "mappedPatchBase.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::tritiumInterfaceFvPatchScalarField::tritiumInterfaceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF)
{}


Foam::tritiumInterfaceFvPatchScalarField::tritiumInterfaceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF)
{
    if (!isA<mappedPatchBase>(p.patch()))
    {
        FatalIOErrorInFunction(dict)
            << "Patch " << p.name() << " of field " << iF.name()
            << " in region " << iF.mesh().name()
            << " must be a mapped patch to use " << typeName
            << exit(FatalIOError);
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
    valueFraction() = 0.5;
}


Foam::tritiumInterfaceFvPatchScalarField::tritiumInterfaceFvPatchScalarField
(
    const tritiumInterfaceFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper)
{}


Foam::tritiumInterfaceFvPatchScalarField::tritiumInterfaceFvPatchScalarField
(
    const tritiumInterfaceFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(ptf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::tritiumInterfaceFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // Separate message tag for the mapped-patch communication
    const int oldTag = UPstream::incrMsgType();

    const mappedPatchBase& mpp =
        refCast<const mappedPatchBase>(patch().patch());

    // Own side: solubility and conductance in activity space
    const tritiumSolubility solubility(db());
    const scalarField& T = patch().lookupPatchField<volScalarField>("T");
    const scalarField& D = patch().lookupPatchField<volScalarField>("D");
    const scalarField K(solubility.K(T));
    const scalarField G(D*K*patch().deltaCoeffs());

    // Neighbour side, in neighbour face order
    const fvMesh& nbrMesh = refCast<const fvMesh>(mpp.sampleMesh());
    const fvPatch& nbrPatch =
        nbrMesh.boundary()[mpp.samplePolyPatch().index()];

    const tritiumSolubility nbrSolubility(nbrMesh.thisDb());

    const scalarField& nbrT = nbrPatch.lookupPatchField<volScalarField>("T");
    const scalarField& nbrD = nbrPatch.lookupPatchField<volScalarField>("D");
    const scalarField nbrK(nbrSolubility.K(nbrT));

    if (nbrSolubility.exponent() != solubility.exponent())
    {
        // Sieverts on one side, Henry on the other: the pressure at the
        // face is common, C/K and c/Km are not. Each face is solved
        // exactly for the current cell values and linearised in the own
        // cell value
        scalarField nbrC
        (
            nbrPatch.lookupPatchField<volScalarField>(internalField().name())
                .patchInternalField()
        );
        scalarField nbrGc(nbrD*nbrPatch.deltaCoeffs());
        scalarField nbrKf(nbrK);

        mpp.distribute(nbrC);
        mpp.distribute(nbrGc);
        mpp.distribute(nbrKf);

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
                    nbrGc[facei], nbrKf[facei],
                    CP[facei], nbrC[facei],
                    slope
                );

            valueFraction()[facei] = 1 - slope;
            refValue()[facei] = Cf;
            refGrad()[facei] = patch().deltaCoeffs()[facei]*(Cf - CP[facei]);
        }

        mixedFvPatchScalarField::updateCoeffs();

        UPstream::msgType(oldTag);
        return;
    }

    scalarField nbrActivity
    (
        nbrPatch.lookupPatchField<volScalarField>(internalField().name())
            .patchInternalField()/nbrK
    );
    scalarField nbrG(nbrD*nbrK*nbrPatch.deltaCoeffs());

    // Bring the neighbour values to the own face order
    mpp.distribute(nbrActivity);
    mpp.distribute(nbrG);

    // Face value: (G C + nbrG K nbrActivity)/(G + nbrG)
    valueFraction() = nbrG/(G + nbrG);
    refValue() = K*nbrActivity;
    refGrad() = Zero;

    mixedFvPatchScalarField::updateCoeffs();

    UPstream::msgType(oldTag);
}


void Foam::tritiumInterfaceFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    fvPatchScalarField::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        tritiumInterfaceFvPatchScalarField
    );
}

// ************************************************************************* //
