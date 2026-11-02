/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
------------------------------------------------------------------------------
License
    This file is part of foamForNuclear.

    foamForNuclear is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    foamForNuclear is distributed in the hope that it will be useful, but WITHOUT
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

#include "flangeFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "transformField.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void flangeFvPatchVectorField::calculateAxis()
{
    const vectorField n(patch().nf());

    axis_ = vector::zero;

    if (n.size() > 0)
    {
        axis_ = n[0];
    }

    reduce(axis_, sumOp<vector>());
    axis_ /= mag(axis_) + VSMALL;
}


void flangeFvPatchVectorField::calculateCentre()
{
    const scalarField& magSf = patch().magSf();
    const vectorField& Cf = patch().Cf();

    centre_ = vector::zero;
    scalar sumArea = 0;

    forAll(Cf, facei)
    {
        sumArea += magSf[facei];
        centre_ += Cf[facei]*magSf[facei];
    }

    reduce(centre_, sumOp<vector>());
    reduce(sumArea, sumOp<scalar>());

    centre_ /= sumArea + VSMALL;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

flangeFvPatchVectorField::flangeFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    solidDirectionMixedFvPatchVectorField(p, iF),
    centre_(vector::zero),
    axis_(vector::zero),
    autoCenter_(true),
    autoAxis_(true)
{
    calculateAxis();
    calculateCentre();

    w_ = 0;
    refValue() = vector::zero;
    refGrad() = vector::zero;
    valueFraction() = sqr(patch().nf());
}


flangeFvPatchVectorField::flangeFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict,
    const bool valueRequired
)
:
    solidDirectionMixedFvPatchVectorField(p, iF),
    centre_(vector::zero),
    axis_(vector::zero),
    autoCenter_(true),
    autoAxis_(true)
{
    if (dict.found("axis"))
    {
        axis_ = vector(dict.lookup("axis"));
        axis_ /= mag(axis_) + VSMALL;
        autoAxis_ = false;
    }
    else
    {
        calculateAxis();
    }

    if (dict.found("centre"))
    {
        centre_ = vector(dict.lookup("centre"));
        autoCenter_ = false;
    }
    else
    {
        calculateCentre();
    }

    w_ = 0;
    refValue() = vector::zero;
    refGrad() = vector::zero;

    // Axial only until updateCoeffs sets eTheta
    this->valueFraction() = sqr(patch().nf());

    // Standard directionMixed initialisation: apply initial field value
    Field<vector> normalValue = transform(valueFraction(), refValue());

    Field<vector> gradValue =
        this->patchInternalField() + refGrad()/this->patch().deltaCoeffs();

    const symmTensorField valueFractionCopy = valueFraction();
    Field<vector> transformGradValue =
        transform(I - valueFractionCopy, gradValue);

    Field<vector>::operator=(normalValue + transformGradValue);
}


flangeFvPatchVectorField::flangeFvPatchVectorField
(
    const flangeFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper,
    const bool mappingRequired
)
:
    solidDirectionMixedFvPatchVectorField(ptf, p, iF, mapper),
    centre_(ptf.centre_),
    axis_(ptf.axis_),
    autoCenter_(ptf.autoCenter_),
    autoAxis_(ptf.autoAxis_)
{
    w_ = 0;
}


flangeFvPatchVectorField::flangeFvPatchVectorField
(
    const flangeFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    solidDirectionMixedFvPatchVectorField(ptf, iF),
    centre_(ptf.centre_),
    axis_(ptf.axis_),
    autoCenter_(ptf.autoCenter_),
    autoAxis_(ptf.autoAxis_)
{
    w_ = 0;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void flangeFvPatchVectorField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    solidDirectionMixedFvPatchVectorField::autoMap(m);
}


void flangeFvPatchVectorField::rmap
(
    const fvPatchField<vector>& ptf,
    const labelList& addr
)
{
    solidDirectionMixedFvPatchVectorField::rmap(ptf, addr);
}

void flangeFvPatchVectorField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    // Small-strain incremental solver with mesh update
    bool smallStrainIncUpdated = false;
    if
    (
        internalField().name() == "DD"
     && !patch().boundaryMesh().mesh().foundObject<volTensorField>("Finv")
    )
    {
        smallStrainIncUpdated = true;
    }

    // Zero total axial and circumferential displacement
    vectorField disp(patch().size(), vector::zero);

    if (internalField().name() == "DD")
    {
        // Incremental solver: DD = -D_old
        const volVectorField& Dold =
            db().lookupObject<volVectorField>("D").oldTime();

        disp -= Dold.boundaryField()[patch().index()];
    }

    refValue() = disp;

    // Per-face valueFraction: fix n and eTheta, free eR
    const vectorField& Cf = patch().Cf();
    const vectorField n(patch().nf());

    symmTensorField VF(patch().size());

    forAll(Cf, facei)
    {
        vector r = Cf[facei] - centre_;
        r -= (r & axis_)*axis_;

        vector eR = vector::zero;
        if (mag(r) > SMALL)
        {
            eR = r/mag(r);
        }

        vector eTheta = axis_ ^ eR;

        VF[facei] = sqr(n[facei]) + sqr(eTheta);
    }

    valueFraction() = VF;

    // Set gradient to force zero traction in the free (radial) direction
    const fvPatchField<scalar>& mu =
        patch().lookupPatchField<volScalarField, scalar>("mu");

    const fvPatchField<scalar>& lambda =
        patch().lookupPatchField<volScalarField, scalar>("lambda");

    const fvPatchField<tensor>& sigmaExp = smallStrainIncUpdated ?
        patch().lookupPatchField<volTensorField, tensor>("DSigmaExp") :
        patch().lookupPatchField<volTensorField, tensor>("sigmaExp");

    scalarField twoMuLambda(2*mu + lambda);

    refGrad() = -(n & sigmaExp) / twoMuLambda;

    solidDirectionMixedFvPatchVectorField::updateCoeffs();
}


void flangeFvPatchVectorField::write(Ostream& os) const
{
    solidDirectionMixedFvPatchVectorField::write(os);

    os.writeKeyword("centre") << centre_ << token::END_STATEMENT << nl;
    os.writeKeyword("axis") << axis_ << token::END_STATEMENT << nl;
}


makePatchTypeField
(
    fvPatchVectorField,
    flangeFvPatchVectorField
);


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
