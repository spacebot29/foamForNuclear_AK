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

#include "diffusionNeutronics.H"
#include "groupFields.H"
#include "zeroGradientFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"
#include "fvm.H"
#include "fvc.H"
#include "fvMatrices.H"
#include "volFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(diffusionNeutronics, 0);

    addToRunTimeSelectionTable
    (
        solver,
        diffusionNeutronics,
        dynamicFvMesh
    );
}
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::solvers::diffusionNeutronics::readControls
(
    const dictionary& neutronTransport
)
{
    readAccelerationControls(neutronTransport);

    // Integrals of the fluxes over the last Aitken iterations. They must
    // persist across the inner iterations of the call
    aitken_.counter = 0;
    aitken_.no = 0;
    aitken_.yesNo = true;
    aitken_.i0 = scalarList(xs_.energyGroups(), Zero);
    aitken_.i1 = scalarList(xs_.energyGroups(), Zero);
    aitken_.i2 = scalarList(xs_.energyGroups(), Zero);
}


Foam::tmp<Foam::fvMatrix<Foam::scalar>>
Foam::solvers::diffusionNeutronics::groupOperator(const label energyI) const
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
    -   fvm::laplacian
        (
            D[energyI]/discFactor[energyI],
            fluxStar_[energyI]
        )
    -   fvm::Sp
        (
            (
                nuSigmaEff[energyI]/keff_*
                (1.0-BetaTot)*
                chiPrompt[energyI]*
                (1-eigenvalueNeutronics_)
            -   sigmaRemoval[energyI]
            )/discFactor[energyI],
            fluxStar_[energyI]
        )
    -   externalSourceFlux_[energyI]
      * externalSourceModulation_
      * externalSourceNeutronics_
    );
}


void Foam::solvers::diffusionNeutronics::assembleGroupMatrices()
{
    // One value() call per call: the time profile keeps state for FMU
    // inputs
    externalSourceModulation_ = 1.0;
    if (externalSourceModulationTimeProfile_.valid())
    {
        externalSourceModulation_ =
            externalSourceModulationTimeProfile_.value(
                mesh_.time().timeOutputValue()
            );
    }

    spatialNeutronics::assembleGroupMatrices();
}


void Foam::solvers::diffusionNeutronics::solveGroups(scalar& neutroResidual)
{
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const PtrList<volScalarField>& chiDelayed = xs_.chiDelayed();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();
    volScalarField& fissionSource = neutroSource();
    const volScalarField& delayedSource = delayedNeutroSource();
    const volScalarField& scatteringSource = scatteringSourceExtra();

    neutroResidual = 0.0;

    if (aitkenAcceleration_)
    {
        aitkenAcceleration();
    }

    forAll(flux_, energyI)
    {
        setAlbedoFields(energyI);
        updateScatteringSource(energyI);
        fissionSource -=
            nuSigmaEff[energyI] * flux_[energyI] * (1-eigenvalueNeutronics_);

        // Operator of the group: assembled now in eigenvalue mode, the one
        // of groupMatrices_ (copied) in transient mode
        const tmp<fvMatrix<scalar>> tgroupOperator
        (
            groupOperatorForSolve(energyI)
        );

        fvMatrix<scalar> neutroEq
        (
            tgroupOperator
          - fissionSource * (1.0-BetaTot) * chiPrompt[energyI]/keff_
          - delayedSource * chiDelayed[energyI]
          - scatteringSource
        );

        scalar initRes = neutroEq.solve().max().initialResidual();
        neutroResidual = max(neutroResidual,initRes);

        residual_ = max(neutroEq.solve().max().initialResidual(), residual_);

        flux_[energyI]=fluxStar_[energyI]/discFactor[energyI];
        flux_[energyI].correctBoundaryConditions();
        fissionSource +=
            nuSigmaEff[energyI] * flux_[energyI] * (1-eigenvalueNeutronics_);
    }
}


void Foam::solvers::diffusionNeutronics::printFinalResidual
(
    const label neutroIter,
    const scalar neutroResidual,
    const scalar pTot
) const
{
    Info<< "power: " << pTot << nl
        << "Final neutroResidual at neutroIter no "
        << neutroIter << ": "  << neutroResidual
        << " - pow:" << pTot
        << endl;
}


void Foam::solvers::diffusionNeutronics::integralPredictor()
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();
    const volScalarField& neutroSource_ = neutroSource();
    const volScalarField& delayedNeutroSource_ = delayedNeutroSource();
    const volScalarField& scatteringSourceExtra_ = scatteringSourceExtra();

    #include "integralPredictor.H"
}


void Foam::solvers::diffusionNeutronics::implicitPredictor()
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const List<List<PtrList<volScalarField>>>& sigmaFromToP =
        xs_.sigmaFromTo();
    const List<PtrList<volScalarField>>& sigmaFromTo = sigmaFromToP[0];
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const PtrList<volScalarField>& chiDelayed = xs_.chiDelayed();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();
    const volScalarField& delayedNeutroSource_ = delayedNeutroSource();

    #include "implicitPredictor.H"
}


void Foam::solvers::diffusionNeutronics::aitkenAcceleration()
{
    const PtrList<volScalarField>& discFactor = xs_.discFactor();
    label& aitkenIterCounter = aitken_.counter;
    label& aitkenIterNo = aitken_.no;
    bool& aitkenYesNo = aitken_.yesNo;
    scalarList& integralFlux0 = aitken_.i0;
    scalarList& integralFlux1 = aitken_.i1;
    scalarList& integralFlux2 = aitken_.i2;

    #include "aitkenAcceleration.H"
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::diffusionNeutronics::diffusionNeutronics
(
    dynamicFvMesh& mesh
)
:
    spatialNeutronics(mesh, fieldOptions()),
    defaultExternalSourceFlux_
    (
        IOobject
        (
            "defaultExternalSourceFlux",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless/dimVol/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    externalSourceFlux_(xs_.energyGroups())
{
    checkStoredScattering();

    // In eigenvalue mode the group equations would carry the external
    // source, and keff would not be an eigenvalue
    if (eigenvalueNeutronics_ && externalSourceNeutronics_)
    {
        FatalIOErrorInFunction(static_cast<const dictionary&>(*this))
            << "eigenvalueNeutronics and externalSourceNeutronics are both"
            << " true: with the external source keff is not an eigenvalue."
            << " Set eigenvalueNeutronics false for a source-driven"
            << " (subcritical) calculation, or externalSourceNeutronics false"
            << " for a keff calculation" << nl
            << exit(FatalIOError);
    }

    maxDeltaTFirstStepGuard_ = true;

    neutronicsModels::createGroupFields
    (
        externalSourceFlux_,
        "externalSourceFlux",
        defaultExternalSourceFlux_,
        externalSourceNeutronics_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    );

    updateOneGroupFlux();
}


// ************************************************************************* //
