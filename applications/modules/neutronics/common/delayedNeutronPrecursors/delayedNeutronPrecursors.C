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
#include "groupFields.H"
#include "zeroGradientFvPatchFields.H"
#include "fvm.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::delayedNeutronPrecursors::delayedNeutronPrecursors
(
    const fvMesh& mesh,
    const XS& xs,
    const autoPtr<liquidFuelTransport>& transport,
    const word& prefix,
    const dimensionSet& dims,
    const bool eigenvalue
)
:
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
    createGroupFields
    (
        precStar_,
        prefixedName(prefix, "precStar"),
        defaultPrec_
    );
    createGroupFields(prec_, prefixedName(prefix, "prec"), defaultPrec_);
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

    if (transport_)
    {
        const volScalarField& alpha = transport_->alpha();
        const surfaceScalarField& phi = transport_->phi();

        // Terms that are the same for all groups: continuity coefficient
        // (with ddt(alpha) in transient mode) and face diffusivity. In
        // eigenvalue mode the equation has no time derivative
        const bool transient = (timeFactor_ != 0);
        const tmp<volScalarField> tcontinuity
        (
            transport_->continuityCoeff(transient)
        );
        const tmp<surfaceScalarField> tdiffusivity
        (
            transport_->faceDiffusivity()
        );
        const tmp<volScalarField> tddtCoeff
        (
            transient ? tmp<volScalarField>(alpha) : tmp<volScalarField>()
        );

        forAll(prec_, precI)
        {
            fvScalarMatrix precEq
            (
                precursorTransportEqn
                (
                    precStar_[precI],
                    tddtCoeff,
                    lambda[precI]*alpha,
                    fissionSource/keff*Beta[precI],
                    phi,
                    "div(phi_,precStar_)",
                    tmp<volScalarField>(tcontinuity()),
                    tmp<surfaceScalarField>(tdiffusivity())
                )
            );
            precEq.solve();
            prec_[precI] = precStar_[precI] * alpha; // Precs per total volume
            prec_[precI].correctBoundaryConditions();
        }
    }
    else
    {
        // Diagonal equations; the time derivative in transient mode only,
        // so that no old-time level of prec<k> is stored in eigenvalue mode
        const bool transient = (timeFactor_ != 0);

        forAll(prec_, precI)
        {
            fvScalarMatrix precEq
            (
                transient
              ? fvm::ddt(timeFactor_, prec_[precI])
              + fvm::Sp(lambda[precI], prec_[precI])
              : fvm::Sp(lambda[precI], prec_[precI])
            );
            precEq -= fissionSource/keff*Beta[precI];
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

    if (transport_)
    {
        const volScalarField& alpha = transport_->alpha();
        const surfaceScalarField& phi = transport_->phi();

        // Face diffusivity alpha D, the same for all groups. The convection
        // with -phi has no continuity correction: it is the adjoint of the
        // corrected forward convection div(phi C) - C div(phi)
        const bool transient = (timeFactor_ != 0);
        const tmp<surfaceScalarField> tdiffusivity
        (
            transport_->faceDiffusivity()
        );
        const tmp<volScalarField> tddtCoeff
        (
            transient ? tmp<volScalarField>(alpha) : tmp<volScalarField>()
        );

        forAll(prec_, precI)
        {
            // Convection with -phi, with the scheme of the forward
            // convection (entry div(phi_,precStar_)): with upwind, the
            // matrix is the transpose of the forward one. Without the
            // entry, the default divergence scheme (Gauss linear in the
            // tutorials) makes the steady equation lose diagonal dominance
            // and its iterative solve diverge (2D_MSFR)
            fvScalarMatrix precEq
            (
                precursorTransportEqn
                (
                    precStar_[precI],
                    tddtCoeff,
                    lambda[precI]*alpha,
                    chiDelayedFlux*lambda[precI],
                    -phi,
                    "div(phi_,precStar_)",
                    tmp<volScalarField>(),
                    tmp<surfaceScalarField>(tdiffusivity())
                )
            );
            precEq.solve();
            prec_[precI] = precStar_[precI]*alpha; // Per total volume
            prec_[precI].correctBoundaryConditions();
        }
    }
    else
    {
        // Diagonal equations; the time derivative in transient mode only
        // (the adjoint solver runs in eigenvalue mode only)
        const bool transient = (timeFactor_ != 0);

        forAll(prec_, precI)
        {
            fvScalarMatrix precEq
            (
                transient
              ? fvm::ddt(timeFactor_, prec_[precI])
              + fvm::Sp(lambda[precI], prec_[precI])
              : fvm::Sp(lambda[precI], prec_[precI])
            );
            precEq -= chiDelayedFlux*lambda[precI];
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
