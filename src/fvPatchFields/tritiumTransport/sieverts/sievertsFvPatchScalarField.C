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

#include "sievertsFvPatchScalarField.H"
#include "tritiumSolubility.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::sievertsFvPatchScalarField::gasFlux
(
    scalar& G0,
    scalar& G1,
    scalar& n
) const
{
    const tritiumSolubility solubility(db());
    const scalarField K(solubility.K(patchT()));
    const scalarField DdA(patchD()*patch().deltaCoeffs()*patch().magSf());

    G0 = sum(DdA*patchInternalField());
    G1 = sum(DdA*K);
    n = solubility.exponent();
}


void Foam::sievertsFvPatchScalarField::setCoefficients(const scalar p)
{
    const tritiumSolubility solubility(db());

    refValue() = solubility.concentration(patchT(), p);
    refGrad() = Zero;
    valueFraction() = 1;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sievertsFvPatchScalarField::sievertsFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    tritiumGasSurfaceFvPatchScalarField(p, iF)
{}


Foam::sievertsFvPatchScalarField::sievertsFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    tritiumGasSurfaceFvPatchScalarField(p, iF, dict)
{}


Foam::sievertsFvPatchScalarField::sievertsFvPatchScalarField
(
    const sievertsFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    tritiumGasSurfaceFvPatchScalarField(ptf, p, iF, mapper)
{}


Foam::sievertsFvPatchScalarField::sievertsFvPatchScalarField
(
    const sievertsFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    tritiumGasSurfaceFvPatchScalarField(ptf, iF)
{}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        sievertsFvPatchScalarField
    );
}

// ************************************************************************* //
