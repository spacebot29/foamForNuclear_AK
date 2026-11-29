/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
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

#include "delayedNeutronPrecursors.H"
#include "precursorTransportEqn.H"
#include "zeroGradientFvPatchFields.H"
#include "fvm.H"
#include "fvMatrices.H"

#include <cctype>

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::word Foam::neutronicsModels::delayedNeutronPrecursors::prefixedName
(
    const word& prefix,
    const word& name
)
{
    if (prefix.empty())
    {
        return name;
    }

    word capitalised(name);
    capitalised[0] = std::toupper(capitalised[0]);

    return prefix + capitalised;
}


void Foam::neutronicsModels::delayedNeutronPrecursors::createFields
(
    PtrList<volScalarField>& fields,
    const word& familyName
) const
{
    forAll(fields, precI)
    {
        fields.set
        (
            precI,
            new volScalarField
            (
                IOobject
                (
                    familyName + Foam::name(precI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                defaultPrec_
            )
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::delayedNeutronPrecursors::delayedNeutronPrecursors
(
    const fvMesh& mesh,
    const neutronicsXS& xs,
    const autoPtr<liquidFuelTransport>& transport,
    const word& prefix,
    const dimensionSet& dims,
    const bool eigenvalue
)
:
    mesh_(mesh),
    xs_(xs),
    transport_(transport),
    timeFactor_(eigenvalue ? 0 : 1),
    defaultPrec_
    (
        IOobject
        (
            prefixedName(prefix, "defaultPrec"),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dims, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    precStar_(xs.precGroups()),
    prec_(xs.precGroups())
{
    createFields(precStar_, prefixedName(prefix, "precStar"));
    createFields(prec_, prefixedName(prefix, "prec"));
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::neutronicsModels::delayedNeutronPrecursors::correct
(
    const volScalarField& fissionSource,
    const scalar keff
)
{
    const PtrList<volScalarField>& Beta = xs_.Beta();
    const PtrList<volScalarField>& lambda = xs_.lambda();

    forAll(prec_, precI)
    {
        if (transport_)
        {
            const volScalarField& alpha = transport_->alpha();
            const surfaceScalarField& phi = transport_->phi();
            const volScalarField& diffCoeffPrec =
                transport_->diffCoeffPrec();

            fvScalarMatrix precEq
            (
                precursorTransportEqn
                (
                    precStar_[precI],
                    alpha*timeFactor_,
                    lambda[precI]*alpha,
                    fissionSource/keff*Beta[precI],
                    phi,
                    "div(phi_,precStar_)",
                    tmp<volScalarField>(),
                    tmp<volScalarField>(diffCoeffPrec)
                )
            );
            precEq.solve();
            prec_[precI] = precStar_[precI] * alpha; // Precs per total volume
            prec_[precI].correctBoundaryConditions();
        }
        else
        {
            fvScalarMatrix precEq
            (
                fvm::ddt(timeFactor_, prec_[precI])
            +   fvm::Sp(lambda[precI], prec_[precI])
            -   fissionSource/keff*Beta[precI]
            );
            precEq.solve();
        }
    }
}


void Foam::neutronicsModels::delayedNeutronPrecursors::correctAdjoint
(
    const volScalarField& chiDelayedFlux
)
{
    const PtrList<volScalarField>& lambda = xs_.lambda();

    forAll(prec_, precI)
    {
        if (transport_)
        {
            const volScalarField& alpha = transport_->alpha();
            const surfaceScalarField& phi = transport_->phi();
            const volScalarField& diffCoeffPrec =
                transport_->diffCoeffPrec();

            // Convection with -phi; the empty scheme name selects the
            // fvSchemes entry div(-phi,<name of precStar>)
            fvScalarMatrix precEq
            (
                precursorTransportEqn
                (
                    precStar_[precI],
                    alpha*timeFactor_,
                    lambda[precI]*alpha,
                    chiDelayedFlux*lambda[precI],
                    -phi,
                    word::null,
                    tmp<volScalarField>(),
                    tmp<volScalarField>(diffCoeffPrec)
                )
            );
            precEq.solve();
            prec_[precI] = precStar_[precI]*alpha; // Per total volume
            prec_[precI].correctBoundaryConditions();
        }
        else
        {
            fvScalarMatrix precEq
            (
                fvm::ddt(timeFactor_, prec_[precI])
            +   fvm::Sp(lambda[precI], prec_[precI])
            -   chiDelayedFlux*lambda[precI]
            );
            precEq.solve();
        }
    }
}


void Foam::neutronicsModels::delayedNeutronPrecursors::weightedSum
(
    const PtrList<volScalarField>& w,
    volScalarField& result
) const
{
    result *= 0.0;
    forAll(prec_, precI)
    {
        result += w[precI]*prec_[precI];
    }
}


// ************************************************************************* //
