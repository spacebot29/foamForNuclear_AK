/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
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

    This particular snippet of code is developed according to the developer's
    knowledge and experience in OpenFOAM. The users should be aware that
    there is a chance of bugs in the code, though we've thoroughly test it.
    The source code may not be in the OpenFOAM coding style, and it might not
    be making use of inheritance of classes to full extent.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "averagedMappedFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "one.H"
#include "mappedPatchBase.H"
#include "surfaceFields.H" 

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::averagedMappedFvPatchScalarField::
averagedMappedFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    correctPressureHead_(false)
{}


Foam::averagedMappedFvPatchScalarField::
averagedMappedFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict),
    correctPressureHead_(dict.getOrDefault<bool>("correctPressureHead", false))
{

}


Foam::averagedMappedFvPatchScalarField::
averagedMappedFvPatchScalarField
(
    const averagedMappedFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    correctPressureHead_(ptf.correctPressureHead_)
{}


Foam::averagedMappedFvPatchScalarField::
averagedMappedFvPatchScalarField
(
    const averagedMappedFvPatchScalarField& ptf
)
:
    fixedValueFvPatchField<scalar>(ptf),
    correctPressureHead_(ptf.correctPressureHead_)
{}


Foam::averagedMappedFvPatchScalarField::
averagedMappedFvPatchScalarField
(
    const averagedMappedFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(ptf, iF),
    correctPressureHead_(ptf.correctPressureHead_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::averagedMappedFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const mappedPatchBase& mpp = refCast<const mappedPatchBase>
    (
        this->patch().patch()
    );

    const polyMesh& nbrMesh = mpp.sampleMesh();
    const fvMesh& nbrFvMesh = refCast<const fvMesh>(nbrMesh);

    const fvPatch& nbrPatch =
        nbrFvMesh.boundary()[mpp.samplePolyPatch().index()];

    // Lookup the same field name on the neighbour region
    const volScalarField& nbrField =
        nbrFvMesh.lookupObject<volScalarField>(this->internalField().name());

    // Extract neighbour patch values
    const scalarField& nbrPatchField =
        nbrField.boundaryField()[nbrPatch.index()];

    // Compute average BEFORE mapping
    scalar avg = gAverage(nbrPatchField);

    // For pressure, correct 

    if(correctPressureHead_)
    {

        const volScalarField& totalPressure =
            nbrFvMesh.lookupObject<volScalarField>("p");

        const scalarField& totalPressureField =
            totalPressure.boundaryField()[nbrPatch.index()];

        avg = gAverage(totalPressureField);
    }

    // Assign the same value to all faces of this patch
    this->operator==(avg);

    fixedValueFvPatchScalarField::updateCoeffs();
}



void Foam::averagedMappedFvPatchScalarField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    writeEntry("value", os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
   makePatchTypeField
   (
       fvPatchScalarField,
       averagedMappedFvPatchScalarField
   );
}


// ************************************************************************* //
