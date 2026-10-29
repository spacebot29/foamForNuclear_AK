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

#include "recombinationFvPatchScalarField.H"
#include "tritiumArrhenius.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::scalarField>
Foam::recombinationFvPatchScalarField::Kr() const
{
    const scalarField& T = patchT();
    auto tK = tmp<scalarField>::New(T.size());

    forAll(T, facei)
    {
        tK.ref()[facei] = tritium::arrhenius(Kr0_, Er_, T[facei]);
    }

    return tK;
}


Foam::tmp<Foam::scalarField>
Foam::recombinationFvPatchScalarField::Kd() const
{
    const scalarField& T = patchT();
    auto tK = tmp<scalarField>::New(T.size());

    forAll(T, facei)
    {
        tK.ref()[facei] = tritium::arrhenius(Kd0_, Ed_, T[facei]);
    }

    return tK;
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::recombinationFvPatchScalarField::gasFlux
(
    scalar& G0,
    scalar& G1,
    scalar& n
) const
{
    const scalarField& magSf = patch().magSf();
    const scalarField& C = *this;

    G0 = sum(Kr()*sqr(C)*magSf);
    G1 = sum(Kd()*magSf);
    n = 1;
}


void Foam::recombinationFvPatchScalarField::setCoefficients(const scalar p)
{
    // Linearise J(C) = Kr C^2 - Kd p around the current face value C0:
    //   J ~ J0 + dJdC (C - C0),  with dJdC = 2 Kr C0
    // and balance it with the diffusive flux D (Ccell - C) deltaCoeff.
    const scalarField C0(max(*this, scalar(0)));
    const scalarField KrC0(Kr()*C0);
    const scalarField J0(KrC0*C0 - Kd()*p);
    const scalarField dJdC(2*KrC0);
    const scalarField& D = patchD();

    valueFraction() = dJdC/(D*patch().deltaCoeffs() + dJdC);
    refValue() = C0;
    refGrad() = -J0/D;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::recombinationFvPatchScalarField::recombinationFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    tritiumGasSurfaceFvPatchScalarField(p, iF),
    Kr0_(0),
    Er_(0),
    Kd0_(0),
    Ed_(0)
{}


Foam::recombinationFvPatchScalarField::recombinationFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    tritiumGasSurfaceFvPatchScalarField(p, iF, dict),
    Kr0_(dict.get<scalar>("Kr0")),
    Er_(dict.getOrDefault<scalar>("Er", 0)),
    Kd0_(dict.getOrDefault<scalar>("Kd0", 0)),
    Ed_(dict.getOrDefault<scalar>("Ed", 0))
{}


Foam::recombinationFvPatchScalarField::recombinationFvPatchScalarField
(
    const recombinationFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    tritiumGasSurfaceFvPatchScalarField(ptf, p, iF, mapper),
    Kr0_(ptf.Kr0_),
    Er_(ptf.Er_),
    Kd0_(ptf.Kd0_),
    Ed_(ptf.Ed_)
{}


Foam::recombinationFvPatchScalarField::recombinationFvPatchScalarField
(
    const recombinationFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    tritiumGasSurfaceFvPatchScalarField(ptf, iF),
    Kr0_(ptf.Kr0_),
    Er_(ptf.Er_),
    Kd0_(ptf.Kd0_),
    Ed_(ptf.Ed_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::recombinationFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    os.writeEntry("Kr0", Kr0_);
    os.writeEntry("Er", Er_);
    os.writeEntry("Kd0", Kd0_);
    os.writeEntry("Ed", Ed_);
    writeGas(os);
    fvPatchScalarField::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        recombinationFvPatchScalarField
    );
}

// ************************************************************************* //
