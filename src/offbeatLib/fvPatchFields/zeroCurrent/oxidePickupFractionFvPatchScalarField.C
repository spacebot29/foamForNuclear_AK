/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011-2013 OpenFOAM Foundation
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

#include "oxidePickupFractionFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "fvm.H"
#include "fvc.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

oxidePickupFractionFvPatchScalarField::oxidePickupFractionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    hydrogenTransportFvPatchScalarField(p, iF),
    MH_(1.00784),
    MZr_(91.224),
    pickupFrac_(0.15)
{}

oxidePickupFractionFvPatchScalarField::oxidePickupFractionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    hydrogenTransportFvPatchScalarField(p, iF, dict),
    MH_(1.00784),
    MZr_(91.224),
    pickupFrac_(dict.lookupOrDefault<scalar>("pickupFraction", 0.15))
{
    if (dict.lookupOrDefault<bool>("volFactor", false))
    {
        FatalIOErrorInFunction(dict)
            << "volFactor is no longer available: it multiplied the ingress "
            << "rate by the oxide/metal area ratio (0.06 at 30 um of oxide). "
            << "Remove volFactor, rInner and rOuter."
            << exit(FatalIOError);
    }
}

oxidePickupFractionFvPatchScalarField::oxidePickupFractionFvPatchScalarField
(
    const oxidePickupFractionFvPatchScalarField& tdpvf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    hydrogenTransportFvPatchScalarField(tdpvf, p, iF, mapper),
    MH_(1.00784),
    MZr_(91.224),
    pickupFrac_(tdpvf.pickupFrac_)
{}


oxidePickupFractionFvPatchScalarField::oxidePickupFractionFvPatchScalarField
(
    const oxidePickupFractionFvPatchScalarField& tdpvf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    hydrogenTransportFvPatchScalarField(tdpvf, iF),
    MH_(tdpvf.MH_),
    MZr_(tdpvf.MZr_),
    pickupFrac_(tdpvf.pickupFrac_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void oxidePickupFractionFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    hydrogenTransportFvPatchScalarField::autoMap(m);
}


void oxidePickupFractionFvPatchScalarField::rmap
(
    const fvPatchScalarField& ptf,
    const labelList& addr
)
{
    hydrogenTransportFvPatchScalarField::rmap(ptf, addr);
}


void oxidePickupFractionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    //- Entering hydrogen flux from oxydation rate of the clad outer wall
    // Oxide thickness and its increase over the time step
    const surfaceScalarField& oxide =
        this->db().lookupObject<surfaceScalarField>("oxideThickness");
    const label patchi = this->patch().index();
    const scalarField& oxTh = oxide.boundaryField()[patchi];
    const scalarField dOx(oxTh - oxide.oldTime().boundaryField()[patchi]);

    //- Oxide thickness growthRate
    const scalar dt = this->db().time().deltaTValue();
    scalarField growthRate = dOx/dt;

    // Ingress rate from Courty, Motta, et al.
    // Pilling-Bedworth ratio for Zr = 1.56
    ingressRate_ = 1e6 * 4 * pickupFrac_ / 1.56 * MH_ / MZr_ * growthRate;

    if (debug)
    {
        Info<< "Hydrogen uptake summary: " << nl
            << tab << "thickness: " << oxTh << nl
            << tab << "dOx: " << dOx << nl
            << tab << "growth rate: " << growthRate << nl
            << tab << "Ingress rate: " << ingressRate_ << nl
            << endl;
    }

    hydrogenTransportFvPatchScalarField::updateCoeffs();
}

void oxidePickupFractionFvPatchScalarField::write(Ostream& os) const
{
    hydrogenTransportFvPatchScalarField::write(os);
#ifdef OPENFOAMFOUNDATION
    writeEntryIfDifferent<scalar>(os, "pickupFraction", 0.15, pickupFrac_);

#elif OPENFOAMESI
    os.writeEntryIfDifferent<scalar>("pickupFraction", 0.15, pickupFrac_);
#endif
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchScalarField,
    oxidePickupFractionFvPatchScalarField
);

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
