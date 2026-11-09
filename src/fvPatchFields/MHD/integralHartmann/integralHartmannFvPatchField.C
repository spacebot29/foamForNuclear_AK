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

#include "integralHartmannFvPatchField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "fluidThermo.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::integralHartmannFvPatchField::integralHartmannFvPatchField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    thinConductiveWallFvPatchField(p, iF)
{}


Foam::integralHartmannFvPatchField::integralHartmannFvPatchField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const Foam::zero
)
:
    thinConductiveWallFvPatchField(p, iF, Zero)
{}


Foam::integralHartmannFvPatchField::integralHartmannFvPatchField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    thinConductiveWallFvPatchField(p, iF, dict)
{}


Foam::integralHartmannFvPatchField::integralHartmannFvPatchField
(
    const integralHartmannFvPatchField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    thinConductiveWallFvPatchField(ptf, p, iF, mapper)
{}


Foam::integralHartmannFvPatchField::integralHartmannFvPatchField
(
    const integralHartmannFvPatchField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    thinConductiveWallFvPatchField(ptf, iF)
{}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

Foam::tmp<Foam::scalarField>
Foam::integralHartmannFvPatchField::wallConductance() const
{
    // Face value of sigma, as in the potential equation
    const scalarField& sigmaw =
        db().lookupObject<volScalarField>("sigma")
       .boundaryField()[patch().index()];

    // Dynamic viscosity on the patch (rho*nu = mu)
    const fluidThermo& thermo =
        db().lookupObject<fluidThermo>(fluidThermo::dictName);
    const scalarField mu(thermo.mu(patch().index()));

    // Normal component of B, clamped to SMALL after the checks below
    const vectorField& B0p =
        db().lookupObject<volVectorField>("B0").boundaryField()[patch().index()];
    scalarField Bn(mag(B0p & patch().nf()));

    // Once per patch: faces (nearly) parallel to B, where the model does not
    // apply, and faces where the Hartmann layer is thicker than the distance
    // to the first cell centre, i.e. resolved by the mesh
    if (!checkedLayer_)
    {
        label nParallel = 0;
        label nResolved = 0;
        forAll(Bn, facei)
        {
            if (Bn[facei] < 0.3*mag(B0p[facei]) || Bn[facei] < SMALL)
            {
                ++nParallel;
            }
            else if
            (
                sqrt(mu[facei]/sigmaw[facei])/Bn[facei]
              > 1/patch().deltaCoeffs()[facei]
            )
            {
                ++nResolved;
            }
        }
        reduce(nParallel, sumOp<label>());
        reduce(nResolved, sumOp<label>());

        if (nParallel)
        {
            WarningInFunction
                << nParallel << " faces of patch " << patch().name()
                << " have |B0.n| < 0.3|B0|. The integral Hartmann layer model"
                << " is meant for walls (nearly) normal to B0: its layer"
                << " conductance sqrt(sigma*mu)/|B0.n| grows without bound as"
                << " B0.n tends to 0, where the faces tend to a perfectly"
                << " conducting wall." << endl;
        }
        if (nResolved)
        {
            WarningInFunction
                << nResolved << " faces of patch " << patch().name()
                << " have a Hartmann layer thicker than the distance to the"
                << " first cell centre, i.e. resolved by the mesh: the integral"
                << " model then adds the layer twice. Use thinConductiveWall"
                << " (or zeroGradient) there instead." << endl;
        }
        checkedLayer_ = true;
    }

    // Wall plus Hartmann layer, sqrt(sigma*mu)/|B.n|
    return cwall() + sqrt(sigmaw*mu)/max(Bn, SMALL);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField(fvPatchScalarField, integralHartmannFvPatchField);
}


// ************************************************************************* //
