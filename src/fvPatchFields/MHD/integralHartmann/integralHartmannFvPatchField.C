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
#include "surfaceFields.H"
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
    fvPatchField<scalar>(p, iF),
    refValue_(p.size(), Zero),
    refGrad_(p.size()),
    valueFraction_(p.size(), Zero),
    cwall_(p.size()),
    timeIndex0_(iF.time().timeIndex())
{}


Foam::integralHartmannFvPatchField::integralHartmannFvPatchField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const Foam::zero
)
:
    fvPatchField<scalar>(p, iF),
    refValue_(p.size(), Zero),
    refGrad_(p.size()),
    valueFraction_(p.size(), Zero),
    cwall_(p.size()),
    timeIndex0_(iF.time().timeIndex())
{}


Foam::integralHartmannFvPatchField::integralHartmannFvPatchField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fvPatchField<scalar>(p, iF, dict, IOobjectOption::NO_READ),
    refValue_(p.size(), Zero),
    // Restart: keep the lagged wall-normal gradient written by write(),
    // otherwise the wall current restarts from zero
    refGrad_
    (
        dict.found("refGradient")
      ? scalarField("refGradient", dict, p.size())
      : scalarField(p.size(), Zero)
    ),
    valueFraction_(p.size(), Zero),
    cwall_(
        dict.found("cwall")
        ? scalarField("cwall", dict, p.size())
        : scalarField(p.size(), dict.get<scalar>("sigma_w") * dict.get<scalar>("t"))
    ),
    timeIndex0_(iF.time().timeIndex())
{
    if (gMin(cwall_) < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Negative wall conductance cwall on patch " << p.name()
            << ". Use cwall >= 0; cwall 0 gives an insulating wall, with the"
            << " current of the Hartmann layer still modelled."
            << exit(FatalIOError);
    }

    evaluate();
}


Foam::integralHartmannFvPatchField::integralHartmannFvPatchField
(
    const integralHartmannFvPatchField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fvPatchField<scalar>(ptf, p, iF, mapper),
    refValue_(ptf.refValue_, mapper),
    refGrad_(ptf.refGrad_, mapper),
    valueFraction_(ptf.valueFraction_, mapper),
    cwall_(ptf.cwall_, mapper),
    timeIndex0_(ptf.timeIndex0_)
{
    if (notNull(iF) && mapper.hasUnmapped())
    {
        WarningInFunction
            << "On field " << iF.name() << " patch " << p.name()
            << " patchField " << this->type()
            << " : mapper does not map all values." << nl
            << "    To avoid this warning fully specify the mapping in derived"
            << " patch fields." << endl;
    }
}


Foam::integralHartmannFvPatchField::integralHartmannFvPatchField
(
    const integralHartmannFvPatchField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fvPatchField<scalar>(ptf, iF),
    refValue_(ptf.refValue_),
    refGrad_(ptf.refGrad_),
    valueFraction_(ptf.valueFraction_),
    cwall_(ptf.cwall_),
    timeIndex0_(ptf.timeIndex0_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void Foam::integralHartmannFvPatchField::updateCoeffs()
{
    if (updated()) return;

    // Look up all relevant quantities
    if (!this->db().foundObject<volVectorField>("gradPot"))
    {
        // Utilities (e.g. decomposePar, foamToVTK) read the field without the
        // MHD solver and without advancing the time index: keep the stored
        // gradient. Once time has advanced since the field was read, the
        // missing field means that the solver does not support the condition.
        if
        (
            !warnedNoGradPot_
         && this->db().time().timeIndex() > timeIndex0_
        )
        {
            WarningInFunction
                << "Field gradPot not found for patch " << patch().name()
                << ": the wall-normal potential gradient is not updated."
                << " This condition needs the onePhaseMHD solver." << endl;
            warnedNoGradPot_ = true;
        }
        return;
    }

    const vectorField n = this->patch().nf();

    const surfaceScalarField& surfLap = db().lookupObject<surfaceScalarField>("surfLap");
    const scalarField& patchsurfLap = surfLap.boundaryField()[patch().index()];

    const surfaceVectorField& UxBf = db().lookupObject<surfaceVectorField>("UxBf");
    const vectorField& patchUxBf = UxBf.boundaryField()[patch().index()];

    // Face value of sigma, as in the face current of the potential equation
    const volScalarField& sigma = db().lookupObject<volScalarField>("sigma");
    const scalarField& sigma_fPatch = sigma.boundaryField()[patch().index()];

    const fluidThermo& thermo = db().lookupObject<fluidThermo>
    (
        fluidThermo::dictName
    );

    // Dynamic viscosity on the patch (rho*nu = mu)
    const scalarField mu(thermo.mu(patch().index()));

    const fvMesh& mesh = this->patch().boundaryMesh().mesh();

    const volVectorField& gradPot = mesh.lookupObject<volVectorField>("gradPot");
    const volVectorField& B0 = db().lookupObject<volVectorField>("B0");


    const tmp<vectorField> tGradPotPatch = gradPot.boundaryField()[this->patch().index()].patchInternalField();
    const vectorField& gradPotPatch = tGradPotPatch();

    // Normal component of B, clamped to SMALL after the checks below
    const vectorField& B0Patch = B0.boundaryField()[patch().index()];
    scalarField Bn(mag(B0Patch & n));

    // Once per patch: faces (nearly) parallel to B, where the model does not
    // apply, and faces where the Hartmann layer is thicker than the distance
    // to the first cell centre, i.e. resolved by the mesh
    if (!checkedLayer_)
    {
        label nParallel = 0;
        label nResolved = 0;
        forAll(Bn, facei)
        {
            if (Bn[facei] < 0.3*mag(B0Patch[facei]) || Bn[facei] < SMALL)
            {
                ++nParallel;
            }
            else if
            (
                sqrt(mu[facei]/sigma_fPatch[facei])/Bn[facei]
              > 1/this->patch().deltaCoeffs()[facei]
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

    forAll(Bn, facei)
    {
        Bn[facei] = max(Bn[facei], SMALL);
    }

    // Effective conductance: wall plus Hartmann layer, sqrt(sigma*mu)/|B.n|
    scalarField ceff = cwall_ + sqrt(sigma_fPatch*mu)/Bn;
    scalarField cl = ceff * (this->patch().deltaCoeffs())/sigma_fPatch;
    scalarField f = cl / (1 + cl);

    // specify wall normal potential gradient; f/cl written as 1/(1 + cl)
    refGrad_ = (
        (f * (gradPotPatch & n)) +
        (f * patchsurfLap / this->patch().deltaCoeffs()) +
        ((patchUxBf & n)/(1 + cl))
        );

    valueFraction_ = valueFraction_ * 0;
    refValue_ = refValue_ * 0;
}

void Foam::integralHartmannFvPatchField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    fvPatchField<scalar>::autoMap(m);
    refValue_.autoMap(m);
    refGrad_.autoMap(m);
    valueFraction_.autoMap(m);
    cwall_.autoMap(m);
}


void Foam::integralHartmannFvPatchField::rmap
(
    const fvPatchField<scalar>& ptf,
    const labelList& addr
)
{
    fvPatchField<scalar>::rmap(ptf, addr);

    const integralHartmannFvPatchField& mptf =
        refCast<const integralHartmannFvPatchField>(ptf);

    refValue_.rmap(mptf.refValue_, addr);
    refGrad_.rmap(mptf.refGrad_, addr);
    valueFraction_.rmap(mptf.valueFraction_, addr);
    cwall_.rmap(mptf.cwall_, addr);
}


void Foam::integralHartmannFvPatchField::evaluate(const Pstream::commsTypes)
{

    this->updateCoeffs();

    Field<scalar>::operator=
    (
        lerp
        (
            this->patchInternalField() + refGrad_/this->patch().deltaCoeffs(),
            refValue_,
            valueFraction_
        )
    );

    fvPatchField<scalar>::evaluate();
}



Foam::tmp<Foam::scalarField>
Foam::integralHartmannFvPatchField::snGrad() const
{
    return refGrad_;
}


Foam::tmp<Foam::scalarField>
Foam::integralHartmannFvPatchField::valueInternalCoeffs
(
    const tmp<scalarField>&
) const
{
    return (1.0 - valueFraction_);
}


Foam::tmp<Foam::scalarField>
Foam::integralHartmannFvPatchField::valueBoundaryCoeffs
(
    const tmp<scalarField>&
) const
{
    return lerp
    (
        refGrad_/this->patch().deltaCoeffs(),
        refValue_,
        valueFraction_
    );
}

Foam::tmp<Foam::scalarField>
Foam::integralHartmannFvPatchField::gradientInternalCoeffs() const
{
    return -1*valueFraction_*this->patch().deltaCoeffs();
}

Foam::tmp<Foam::scalarField>
Foam::integralHartmannFvPatchField::gradientBoundaryCoeffs() const
{
    return lerp
    (
        refGrad_,
        this->patch().deltaCoeffs()*refValue_,
        valueFraction_
    );
}


void Foam::integralHartmannFvPatchField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    refValue_.writeEntry("refValue", os);
    refGrad_.writeEntry("refGradient", os);
    valueFraction_.writeEntry("valueFraction", os);
    cwall_.writeEntry("cwall", os);
    fvPatchField<scalar>::writeValueEntry(os);
}

namespace Foam
{
    makePatchTypeField(fvPatchScalarField, integralHartmannFvPatchField);
} 


// ************************************************************************* //
