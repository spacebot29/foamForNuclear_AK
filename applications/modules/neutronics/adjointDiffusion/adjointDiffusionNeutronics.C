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

#include "adjointDiffusionNeutronics.H"
#include "zeroGradientFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"
#include "fvm.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(adjointDiffusionNeutronics, 0);

    addToRunTimeSelectionTable
    (
        solver,
        adjointDiffusionNeutronics,
        dynamicFvMesh
    );
}
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::solvers::spatialNeutronics::fieldOptions
Foam::solvers::adjointDiffusionNeutronics::adjointFields()
{
    fieldOptions opts;
    opts.prefix = "adjoint";
    opts.precursorDims.reset(dimless/dimArea/dimTime);
    opts.sources = false;

    return opts;
}


void Foam::solvers::adjointDiffusionNeutronics::updatePrecBeta()
{
    precursors_.weightedSum(xs_.Beta(), adjointPrec_beta_);
}


void Foam::solvers::adjointDiffusionNeutronics::beforeIterations()
{
    // Adjoint fission and delayed terms of the group equations and source
    // of the adjoint precursor equations
    weightedFluxSum(xs_.chiPrompt(), adjointFlux_chiP_);
    updatePrecBeta();

    weightedFluxSum(xs_.chiDelayed(), adjointFlux_chiD_);

    // Update mapped fields
    updateLiquidFuelTransport();
}


Foam::tmp<Foam::fvMatrix<Foam::scalar>>
Foam::solvers::adjointDiffusionNeutronics::groupOperator
(
    const label energyI
) const
{
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    return
    (
        fvm::ddt(timeCoefficient(energyI), fluxStar_[energyI])
      - fvm::laplacian
        (
            D[energyI]/discFactor[energyI],
            fluxStar_[energyI]
        )
      - fvm::Sp
        (
            (
                nuSigmaEff[energyI]/keff_*(1.0-BetaTot)
               *chiPrompt[energyI]*(1-eigenvalueNeutronics_)
              - sigmaRemoval[energyI]/discFactor[energyI]
            ),
            fluxStar_[energyI]
        )
    );
}


void Foam::solvers::adjointDiffusionNeutronics::solveGroups
(
    scalar& neutroResidual
)
{
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();
    const volScalarField& scatteringSource = scatteringSourceExtra();

    neutroResidual = 0.0;

    forAll(flux_, energyI)
    {
        setAlbedoFields(energyI);
        updateScatteringSource(energyI, true);
        adjointFlux_chiP_ -=
            chiPrompt[energyI]*flux_[energyI]*(1-eigenvalueNeutronics_);

        // Operator of the group: assembled now in eigenvalue mode, the one
        // of groupMatrices_ (copied) in transient mode
        const tmp<fvMatrix<scalar>> tgroupOperator
        (
            groupOperatorForSolve(energyI)
        );

        fvMatrix<scalar> neutroEq
        (
            tgroupOperator
          - adjointFlux_chiP_*(1.0-BetaTot)*nuSigmaEff[energyI]/keff_
          - 1/keff_*nuSigmaEff[energyI]*adjointPrec_beta_
          - scatteringSource
        );

        // One solve per group and inner iteration. Its initial residual
        // measures the convergence of the inner iterations (as in
        // diffusionNeutronics::solveGroups())
        const scalar initRes = neutroEq.solve().max().initialResidual();
        neutroResidual = max(neutroResidual, initRes);

        Info<< "neutro Residual = " << initRes << nl << endl;

        flux_[energyI]=fluxStar_[energyI]/discFactor[energyI];
        flux_[energyI].correctBoundaryConditions();
        adjointFlux_chiP_ +=
            chiPrompt[energyI]*flux_[energyI]*(1-eigenvalueNeutronics_);
    }
}


void Foam::solvers::adjointDiffusionNeutronics::updatePrecursors()
{
    precursors_.correctAdjoint(adjointFlux_chiD_);

    weightedFluxSum(xs_.chiDelayed(), adjointFlux_chiD_);
    updatePrecBeta();
}


void Foam::solvers::adjointDiffusionNeutronics::printFinalResidual
(
    const label neutroIter,
    const scalar neutroResidual,
    const scalar pTot
) const
{
    Info<< "power: " << pTot << endl;

    Info<< "Final neutroResidual at neutroIter  no " << neutroIter << ": "
        << neutroResidual << " - pow:" << pTot
        << endl;
}


void Foam::solvers::adjointDiffusionNeutronics::endOfStep()
{
    // Adjoint terms of the new fluxes and precursors
    weightedFluxSum(xs_.chiPrompt(), adjointFlux_chiP_);
    weightedFluxSum(xs_.chiDelayed(), adjointFlux_chiD_);
    updatePrecBeta();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::adjointDiffusionNeutronics::adjointDiffusionNeutronics
(
    dynamicFvMesh& mesh
)
:
    spatialNeutronics(mesh, adjointFields()),
    adjointPrec_beta_
    (
        IOobject
        (
            "adjointPrec_beta",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimensionSet(0,-2,-1,0,0,0,0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    adjointFlux_chiP_
    (
        IOobject
        (
            "adjointFlux_chiP",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimensionSet(0,-2,-1,0,0,0,0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    adjointFlux_chiD_
    (
        IOobject
        (
            "adjointFlux_chiD",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimensionSet(0,-2,-1,0,0,0,0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    )
{
    checkStoredScattering();

    // A time-dependent adjoint runs backward in time; this solver has the
    // operator of the adjoint eigenvalue problem only
    if (!eigenvalueNeutronics_)
    {
        FatalIOErrorInFunction(static_cast<const dictionary&>(*this))
            << "adjointDiffusionNeutronics solves the adjoint eigenvalue"
            << " problem only: set eigenvalueNeutronics true (a transient"
            << " adjoint would have to run backward in time)" << nl
            << exit(FatalIOError);
    }

    warnExternalSourceIgnored();

    updateOneGroupFlux();
}


// ************************************************************************* //
