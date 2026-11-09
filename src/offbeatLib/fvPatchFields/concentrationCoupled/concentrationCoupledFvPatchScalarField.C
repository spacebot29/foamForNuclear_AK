/*---------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|                                                                            |
|  Built on OpenFOAM v2512                                                   |
|  Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.           |
-------------------------------------------------------------------------------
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

#include "addToRunTimeSelectionTable.H"
#include "concentrationCoupledFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * Private members  * * * * * * * * * * * * *//

Foam::tmp<Foam::scalarField>
Foam::concentrationCoupledFvPatchScalarField::weights() const
{
    if (!coupled_)
    {
        return patch().weights();
    }

    const fvPatch& nbrPatch = regionCoupledPatch_.neighbFvPatch();

    const scalarField deltas(patch().nf() & patch().delta());

    const scalarField nbrDeltas
    (
        regionCoupledPatch_.regionCoupledPatch().interpolate
        (
            nbrPatch.nf() & nbrPatch.delta()
        )
    );

    const scalarField nbrDiff
    (
        regionCoupledPatch_.regionCoupledPatch().interpolate
        (
            patchDiffusivity(nbrPatch)()
        )
    );

    // Conductances D/delta of the two half cells
    const scalarField alphaP(max(patchDiffusivity(patch())/deltas, VSMALL));
    const scalarField alphaN(max(nbrDiff/max(nbrDeltas, SMALL), VSMALL));

    scalarField alphaEff(1/(1/alphaP + 1/alphaN));

    // The owner side holds the transfer coefficient of the pair
    scalar h = h_;
    if (!regionCoupledPatch_.owner())
    {
        h = refCast<const concentrationCoupledFvPatchScalarField>
        (
            nbrPatch.lookupPatchField<volScalarField, scalar>
            (
                internalField().name()
            )
        ).transferCoefficient();
    }

    if (h > 0)
    {
        alphaEff = 1/(1/alphaEff + 1/h);
    }

    // Face value such that alphaP*(Cf - CP) = alphaEff*(CN - CP)
    return 1 - alphaEff/alphaP;
}


Foam::tmp<Foam::scalarField>
Foam::concentrationCoupledFvPatchScalarField::patchDiffusivity
(
    const fvPatch& p
) const
{
    return tmp<scalarField>
    (
        new scalarField(p.lookupPatchField<volScalarField, scalar>(diffName_))
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::concentrationCoupledFvPatchScalarField::
concentrationCoupledFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    regionCoupledFvPatchScalarField(p, iF),
    diffName_("diff" + iF.name()),
    h_(-1)
{
    regionCoupledFvPatchScalarField::coupled_ = true;
}


Foam::concentrationCoupledFvPatchScalarField::
concentrationCoupledFvPatchScalarField
(
    const concentrationCoupledFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    regionCoupledFvPatchScalarField(ptf, p, iF, mapper),
    diffName_(ptf.diffName_),
    h_(ptf.h_)
{
    regionCoupledFvPatchScalarField::coupled_ = true;
}


Foam::concentrationCoupledFvPatchScalarField::
concentrationCoupledFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    regionCoupledFvPatchScalarField(p, iF, dict),
    diffName_(dict.lookupOrDefault<word>("diffusivity", "diff" + iF.name())),
    h_(dict.lookupOrDefault<scalar>("transferCoefficient", -1))
{
    if (dict.found("transferCoefficient") && h_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "transferCoefficient must be > 0 (" << h_ << " given); "
            << "omit it for no resistance"
            << exit(FatalIOError);
    }

    regionCoupledFvPatchScalarField::coupled_ = true;
}


Foam::concentrationCoupledFvPatchScalarField::
concentrationCoupledFvPatchScalarField
(
    const concentrationCoupledFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    regionCoupledFvPatchScalarField(ptf, iF),
    diffName_(ptf.diffName_),
    h_(ptf.h_)
{
    regionCoupledFvPatchScalarField::coupled_ = true;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::concentrationCoupledFvPatchScalarField::write(Ostream& os) const
{
    regionCoupledFvPatchScalarField::write(os);

#ifdef OPENFOAMFOUNDATION
    writeEntry(os, "diffusivity", diffName_);
    if (h_ > 0)
    {
        writeEntry(os, "transferCoefficient", h_);
    }
#elif OPENFOAMESI
    os.writeEntry("diffusivity", diffName_);
    if (h_ > 0)
    {
        os.writeEntry("transferCoefficient", h_);
    }
#endif
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        concentrationCoupledFvPatchScalarField
    );
};


// ************************************************************************* //
