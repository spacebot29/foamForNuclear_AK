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

#include "kineticSurfaceFvPatchScalarField.H"
#include "tritiumArrhenius.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::scalarField>
Foam::kineticSurfaceFvPatchScalarField::rate
(
    const scalar K0,
    const scalar E
) const
{
    const scalarField& T = patchT();
    auto tK = tmp<scalarField>::New(T.size());

    forAll(T, facei)
    {
        tK.ref()[facei] = tritium::arrhenius(K0, E, T[facei]);
    }

    return tK;
}


Foam::scalar Foam::kineticSurfaceFvPatchScalarField::lossRate() const
{
    if (!ionFlux_)
    {
        return 0;
    }

    return sigma_*ionFlux_->value(db().time().timeOutputValue());
}


Foam::tmp<Foam::scalarField>
Foam::kineticSurfaceFvPatchScalarField::surfacePopulation() const
{
    if (!linearised_)
    {
        return Cs_;
    }

    return min(max(a_ + b_*(*this), scalar(0)), ns_);
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::kineticSurfaceFvPatchScalarField::gasFlux
(
    scalar& G0,
    scalar& G1,
    scalar& n
) const
{
    const scalarField& magSf = patch().magSf();
    const scalarField free(max(1 - Cs_/ns_, scalar(0)));

    G0 = sum((rate(Kr0_, Er_)*sqr(Cs_) + lossRate()*Cs_)*magSf);
    G1 = sum(rate(Kd0_, Ed_)*sqr(free)*magSf);
    n = 1;
}


void Foam::kineticSurfaceFvPatchScalarField::setCoefficients(const scalar p)
{
    // The surface follows the face value of the last solution; at a new time
    // step that value closes the previous step
    if (linearised_)
    {
        const scalarField CsNew(surfacePopulation());
        CsChange_ = gMax(mag(CsNew - Cs_))/max(gMax(CsNew), VSMALL);
        Cs_ = CsNew;
    }

    const label timeIndex = db().time().timeIndex();
    if (timeIndex_ != timeIndex)
    {
        timeIndex_ = timeIndex;
        Cs0_ = Cs_;

        // Not converged until the surface has followed one solution
        CsChange_ = GREAT;
    }

    const scalar rDeltaT = this->rDeltaT();
    const scalarField Kd(rate(Kd0_, Ed_));
    const scalarField Kr(rate(Kr0_, Er_));
    const scalarField ksb(rate(ksb0_, Esb_));
    const scalarField kbs(rate(kbs0_, Ebs_));
    const scalar kLoss = lossRate();
    const scalarField& D = patchD();
    const scalarField& deltaCoeffs = patch().deltaCoeffs();

    scalarField J0(size());
    scalarField J1(size());

    forAll(Cs_, facei)
    {
        const scalar Cs = Cs_[facei];
        const scalar Cm = max(this->operator[](facei), scalar(0));
        const scalar free = max(1 - Cs/ns_, scalar(0));

        // Implicit Euler for the surface, F(Cs, Cm) = 0, and its derivatives
        const scalar F =
            (Cs - Cs0_[facei])*rDeltaT
          - Kd[facei]*p*sqr(free) + Kr[facei]*sqr(Cs)
          + (ksb[facei] + kLoss)*Cs - kbs[facei]*Cm*free;
        const scalar dFdCs =
            rDeltaT + 2*Kd[facei]*p*free/ns_ + 2*Kr[facei]*Cs
          + ksb[facei] + kLoss + kbs[facei]*Cm/ns_;
        const scalar dFdCm = -kbs[facei]*free;

        // Newton step of the surface as a function of the face value:
        // Cs_new = a + b Cm_new
        b_[facei] = -dFdCm/dFdCs;
        a_[facei] = Cs - (F - dFdCm*Cm)/dFdCs;

        // Flux out of the bulk, J = kbs Cm (1 - theta) - ksb Cs, linearised
        // around Cm with Cs following the surface: J ~ J0 + J1 (Cm_new - Cm)
        const scalar dJdCs = -kbs[facei]*Cm/ns_ - ksb[facei];
        J0[facei] = kbs[facei]*Cm*free - ksb[facei]*Cs - dJdCs*F/dFdCs;
        J1[facei] = kbs[facei]*free + dJdCs*b_[facei];
    }

    linearised_ = true;

    // Balance with the diffusive flux D (Ccell - C) deltaCoeff
    valueFraction() = J1/(D*deltaCoeffs + J1);
    refValue() = max(*this, scalar(0));
    refGrad() = -J0/D;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::kineticSurfaceFvPatchScalarField::kineticSurfaceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    tritiumGasSurfaceFvPatchScalarField(p, iF),
    ns_(1),
    Kd0_(0), Ed_(0),
    Kr0_(0), Er_(0),
    ksb0_(0), Esb_(0),
    kbs0_(0), Ebs_(0),
    Cs_(p.size(), Zero),
    Cs0_(p.size(), Zero),
    a_(p.size(), Zero),
    b_(p.size(), Zero),
    linearised_(false),
    timeIndex_(-1),
    CsChange_(GREAT),
    ionFlux_(nullptr),
    sigma_(0)
{}


Foam::kineticSurfaceFvPatchScalarField::kineticSurfaceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    tritiumGasSurfaceFvPatchScalarField(p, iF, dict),
    ns_(dict.get<scalar>("ns")),
    Kd0_(dict.get<scalar>("Kd0")), Ed_(dict.getOrDefault<scalar>("Ed", 0)),
    Kr0_(dict.get<scalar>("Kr0")), Er_(dict.getOrDefault<scalar>("Er", 0)),
    ksb0_(dict.get<scalar>("ksb0")), Esb_(dict.getOrDefault<scalar>("Esb", 0)),
    kbs0_(dict.get<scalar>("kbs0")), Ebs_(dict.getOrDefault<scalar>("Ebs", 0)),
    Cs_
    (
        dict.found("Cs")
      ? scalarField("Cs", dict, p.size())
      : scalarField(p.size(), Zero)
    ),
    Cs0_(Cs_),
    a_(p.size(), Zero),
    b_(p.size(), Zero),
    linearised_(false),
    timeIndex_(-1),
    CsChange_(GREAT),
    ionFlux_(Function1<scalar>::NewIfPresent("ionFlux", dict, &db())),
    sigma_(ionFlux_ ? dict.get<scalar>("desorptionCrossSection") : 0)
{}


Foam::kineticSurfaceFvPatchScalarField::kineticSurfaceFvPatchScalarField
(
    const kineticSurfaceFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    tritiumGasSurfaceFvPatchScalarField(ptf, p, iF, mapper),
    ns_(ptf.ns_),
    Kd0_(ptf.Kd0_), Ed_(ptf.Ed_),
    Kr0_(ptf.Kr0_), Er_(ptf.Er_),
    ksb0_(ptf.ksb0_), Esb_(ptf.Esb_),
    kbs0_(ptf.kbs0_), Ebs_(ptf.Ebs_),
    Cs_(ptf.Cs_, mapper),
    Cs0_(ptf.Cs0_, mapper),
    a_(p.size(), Zero),
    b_(p.size(), Zero),
    linearised_(false),
    timeIndex_(ptf.timeIndex_),
    CsChange_(GREAT),
    ionFlux_(ptf.ionFlux_.clone()),
    sigma_(ptf.sigma_)
{}


Foam::kineticSurfaceFvPatchScalarField::kineticSurfaceFvPatchScalarField
(
    const kineticSurfaceFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    tritiumGasSurfaceFvPatchScalarField(ptf, iF),
    ns_(ptf.ns_),
    Kd0_(ptf.Kd0_), Ed_(ptf.Ed_),
    Kr0_(ptf.Kr0_), Er_(ptf.Er_),
    ksb0_(ptf.ksb0_), Esb_(ptf.Esb_),
    kbs0_(ptf.kbs0_), Ebs_(ptf.Ebs_),
    Cs_(ptf.Cs_),
    Cs0_(ptf.Cs0_),
    a_(ptf.a_),
    b_(ptf.b_),
    linearised_(ptf.linearised_),
    timeIndex_(ptf.timeIndex_),
    CsChange_(GREAT),
    ionFlux_(ptf.ionFlux_.clone()),
    sigma_(ptf.sigma_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::kineticSurfaceFvPatchScalarField::surfaceInventory() const
{
    return gSum(surfacePopulation()*patch().magSf());
}


void Foam::kineticSurfaceFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    tritiumGasSurfaceFvPatchScalarField::autoMap(m);
    Cs_.autoMap(m);
    Cs0_.autoMap(m);
    a_.setSize(size(), Zero);
    b_.setSize(size(), Zero);
    linearised_ = false;
}


void Foam::kineticSurfaceFvPatchScalarField::rmap
(
    const fvPatchScalarField& ptf,
    const labelList& addr
)
{
    tritiumGasSurfaceFvPatchScalarField::rmap(ptf, addr);

    const auto& kptf = refCast<const kineticSurfaceFvPatchScalarField>(ptf);
    Cs_.rmap(kptf.Cs_, addr);
    Cs0_.rmap(kptf.Cs0_, addr);
    a_.setSize(size(), Zero);
    b_.setSize(size(), Zero);
    linearised_ = false;
}


void Foam::kineticSurfaceFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    os.writeEntry("ns", ns_);
    os.writeEntry("Kd0", Kd0_);
    os.writeEntry("Ed", Ed_);
    os.writeEntry("Kr0", Kr0_);
    os.writeEntry("Er", Er_);
    os.writeEntry("ksb0", ksb0_);
    os.writeEntry("Esb", Esb_);
    os.writeEntry("kbs0", kbs0_);
    os.writeEntry("Ebs", Ebs_);
    if (ionFlux_)
    {
        ionFlux_->writeData(os);
        os.writeEntry("desorptionCrossSection", sigma_);
    }
    surfacePopulation()().writeEntry("Cs", os);
    writeGas(os);
    fvPatchScalarField::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        kineticSurfaceFvPatchScalarField
    );
}

// ************************************************************************* //
