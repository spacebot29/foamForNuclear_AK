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

#include "tritiumGasSurfaceFvPatchScalarField.H"
#include "tritiumArrhenius.H"
#include "Constant.H"
#include "volFields.H"
#include "localEulerDdtScheme.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(tritiumGasSurfaceFvPatchScalarField, 0);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::tritiumGasSurfaceFvPatchScalarField::tritiumGasSurfaceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    pressure_(nullptr),
    volume_(0),
    Tgas_(0),
    p_(0),
    p0_(0),
    timeIndex_(-1),
    pChange_(0)
{}


Foam::tritiumGasSurfaceFvPatchScalarField::tritiumGasSurfaceFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF),
    pressure_(nullptr),
    volume_(0),
    Tgas_(0),
    p_(0),
    p0_(0),
    timeIndex_(-1),
    pChange_(0)
{
    if (dict.found("enclosure"))
    {
        const dictionary& encDict = dict.subDict("enclosure");
        volume_ = encDict.get<scalar>("volume");
        Tgas_ = encDict.get<scalar>("temperature");
        p_ = dict.getOrDefault<scalar>("pressure", 0);
        p0_ = p_;
    }
    else if (dict.found("pressure"))
    {
        pressure_ = Function1<scalar>::New("pressure", dict, &db());
    }
    else
    {
        // Vacuum
        pressure_.reset(new Function1Types::Constant<scalar>("pressure", 0));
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


Foam::tritiumGasSurfaceFvPatchScalarField::tritiumGasSurfaceFvPatchScalarField
(
    const tritiumGasSurfaceFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper),
    pressure_(ptf.pressure_.clone()),
    volume_(ptf.volume_),
    Tgas_(ptf.Tgas_),
    p_(ptf.p_),
    p0_(ptf.p0_),
    timeIndex_(ptf.timeIndex_),
    pChange_(0)
{}


Foam::tritiumGasSurfaceFvPatchScalarField::tritiumGasSurfaceFvPatchScalarField
(
    const tritiumGasSurfaceFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(ptf, iF),
    pressure_(ptf.pressure_.clone()),
    volume_(ptf.volume_),
    Tgas_(ptf.Tgas_),
    p_(ptf.p_),
    p0_(ptf.p0_),
    timeIndex_(ptf.timeIndex_),
    pChange_(0)
{}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

const Foam::scalarField&
Foam::tritiumGasSurfaceFvPatchScalarField::patchT() const
{
    return patch().lookupPatchField<volScalarField>("T");
}


const Foam::scalarField&
Foam::tritiumGasSurfaceFvPatchScalarField::patchD() const
{
    return patch().lookupPatchField<volScalarField>("D");
}


Foam::scalar Foam::tritiumGasSurfaceFvPatchScalarField::rDeltaT() const
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();

    if (mesh.schemes().steady() || fv::localEulerDdt::enabled(mesh))
    {
        return 0;
    }

    return 1/db().time().deltaTValue();
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::tritiumGasSurfaceFvPatchScalarField::updateEnclosure()
{
    // Keep the pressure of the previous time step for implicit Euler
    const label timeIndex = db().time().timeIndex();
    if (timeIndex_ != timeIndex)
    {
        timeIndex_ = timeIndex;
        p0_ = p_;
    }

    scalar G0 = 0, G1 = 0, n = 1;
    gasFlux(G0, G1, n);
    reduce(G0, sumOp<scalar>());
    reduce(G1, sumOp<scalar>());

    const scalar pPrev = p_;

    if (rDeltaT() == 0)
    {
        // Steady: no net exchange with the surface, G0 = G1*p^n
        if (G1 > 0)
        {
            p_ = pow(max(G0, scalar(0))/G1, 1/n);
        }
    }
    else
    {
        // Pressure rise per atom released into the gas [Pa]
        const scalar c =
            tritium::kBSI*Tgas_/(2*volume_)*db().time().deltaTValue();

        // Solve p - p0 = c*(G0 - G1*p^n) for p >= 0
        const scalar a = max(p0_ + c*G0, scalar(0));
        const scalar b = c*G1;

        if (n == 1)
        {
            p_ = a/(1 + b);
        }
        else
        {
            // Quadratic in s = sqrt(p): s^2 + b*s - a = 0
            const scalar s = 0.5*(Foam::sqrt(b*b + 4*a) - b);
            p_ = s*s;
        }
    }

    pChange_ = mag(p_ - pPrev)/max(p_, VSMALL);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::tritiumGasSurfaceFvPatchScalarField::pressure() const
{
    if (hasEnclosure())
    {
        return p_;
    }

    return pressure_->value(db().time().timeOutputValue());
}


Foam::scalar Foam::tritiumGasSurfaceFvPatchScalarField::releaseRate() const
{
    scalar G0 = 0, G1 = 0, n = 1;
    gasFlux(G0, G1, n);
    reduce(G0, sumOp<scalar>());
    reduce(G1, sumOp<scalar>());

    return G0 - G1*Foam::pow(pressure(), n);
}


void Foam::tritiumGasSurfaceFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    if (hasEnclosure())
    {
        updateEnclosure();
    }

    setCoefficients(pressure());

    mixedFvPatchScalarField::updateCoeffs();
}


void Foam::tritiumGasSurfaceFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    writeGas(os);
    fvPatchScalarField::writeValueEntry(os);
}


void Foam::tritiumGasSurfaceFvPatchScalarField::writeGas(Ostream& os) const
{
    if (hasEnclosure())
    {
        os.beginBlock("enclosure");
        os.writeEntry("volume", volume_);
        os.writeEntry("temperature", Tgas_);
        os.endBlock();
        os.writeEntry("pressure", p_);
    }
    else
    {
        pressure_->writeData(os);
    }
}


// ************************************************************************* //
