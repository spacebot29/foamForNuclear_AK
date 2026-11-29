/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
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

    This particular snippet of code is developed according to the developer's
    knowledge and experience in OpenFOAM. The users should be aware that
    there is a chance of bugs in the code, though we've thoroughly test it.
    The source code may not be in the OpenFOAM coding style, and it might not
    be making use of inheritance of classes to full extent.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "diffusionNeutronics.H"
#include "zeroGradientFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"
#include "fvm.H"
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
    integralPredictor_ =
        neutronTransport.getOrDefault("integralPredictor", false);
    implicitPredictor_ =
        neutronTransport.getOrDefault("implicitPredictor", false);
    aitkenAcceleration_ =
        neutronTransport.getOrDefault("aitkenAcceleration", false);

    // Integrals of the fluxes over the last Aitken iterations. They must
    // persist across the inner iterations of the call
    aitken_.counter = 0;
    aitken_.no = 0;
    aitken_.yesNo = true;
    aitken_.i0 = scalarList(xs_.energyGroups(), Zero);
    aitken_.i1 = scalarList(xs_.energyGroups(), Zero);
    aitken_.i2 = scalarList(xs_.energyGroups(), Zero);
}


void Foam::solvers::diffusionNeutronics::updateFissionSource()
{
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();

    #include "initializeNeutroSource.H"
}


void Foam::solvers::diffusionNeutronics::updateDelayedSource()
{
    precursors_.weightedSum(xs_.lambda(), delayedNeutroSource_);
}


void Foam::solvers::diffusionNeutronics::updateScatteringSource
(
    const label energyI
)
{
    const List<PtrList<volScalarField>>& sigmaFromTo = xs_.sigmaFromTo()[0];

    #include "calcScatteringSource.H"
}


void Foam::solvers::diffusionNeutronics::updatePrecursors()
{
    precursors_.correct(neutroSource_, keff_);

    updateDelayedSource();
}


void Foam::solvers::diffusionNeutronics::normalise(const scalar pTot)
{
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    forAll(fluxStar_, energyI)
    {
        fluxStar_[energyI] *= pTarget_ / pTot;
        flux_[energyI] = fluxStar_[energyI] / discFactor[energyI];
    }
}


void Foam::solvers::diffusionNeutronics::assembleGroupMatrices()
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    groupMatrices_.resize(xs_.energyGroups());

    scalar externalSourceModulation(1.0);
    if (externalSourceModulationTimeProfile_.valid())
    {
        externalSourceModulation =
            externalSourceModulationTimeProfile_.value(
                mesh_.time().timeOutputValue()
            );
    }

    forAll(groupMatrices_, energyI)
    {
        Dalbedo() = D[energyI];
        fluxStarAlbedo() *= 0.0;
        groupMatrices_.set
        (
            energyI,
            new fvMatrix<scalar>
            (
                fvm::ddt
                (
                    (1-eigenvalueNeutronics_)
                    * IV[energyI]/discFactor[energyI],
                    fluxStar_[energyI]
                )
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
              * externalSourceModulation
              * externalSourceNeutronics_
            )
        );
    }
}


void Foam::solvers::diffusionNeutronics::solveGroups(scalar& neutroResidual)
{
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const PtrList<volScalarField>& chiDelayed = xs_.chiDelayed();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    neutroResidual = 0.0;

    if (aitkenAcceleration_)
    {
        aitkenAcceleration();
    }

    forAll(flux_, energyI)
    {
        Dalbedo() = D[energyI];
        fluxStarAlbedo() *= 0.0;
        updateScatteringSource(energyI);
        neutroSource_ -=
            nuSigmaEff[energyI] * flux_[energyI] * (1-eigenvalueNeutronics_);

        fvMatrix<scalar> neutroEq
        (
            groupMatrices_[energyI]
          - neutroSource_ * (1.0-BetaTot) * chiPrompt[energyI]/keff_
          - delayedNeutroSource_ * chiDelayed[energyI]
          - scatteringSourceExtra_
        );

        scalar initRes = neutroEq.solve().max().initialResidual();
        neutroResidual = max(neutroResidual,initRes);

        residual_ = max(neutroEq.solve().max().initialResidual(), residual_);

        flux_[energyI]=fluxStar_[energyI]/discFactor[energyI];
        flux_[energyI].correctBoundaryConditions();
        neutroSource_ +=
            nuSigmaEff[energyI] * flux_[energyI] * (1-eigenvalueNeutronics_);
    }
}


void Foam::solvers::diffusionNeutronics::updateKeff(const scalar pTot)
{
    #include "calcKeff.H"
}


void Foam::solvers::diffusionNeutronics::integralPredictor()
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    #include "integralPredictor.H"
}


void Foam::solvers::diffusionNeutronics::implicitPredictor()
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const List<PtrList<volScalarField>>& sigmaFromTo = xs_.sigmaFromTo()[0];
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const PtrList<volScalarField>& chiDelayed = xs_.chiDelayed();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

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
    neutronics(mesh, true),
    xs_(mesh),
    flux_(xs_.energyGroups()),
    fluxStar_(xs_.energyGroups()),
    externalSourceFlux_(xs_.energyGroups()),
    defaultFlux_
    (
        IOobject
        (
            "defaultFlux",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),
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
    neutroSource_
    (
        IOobject
        (
            "neutroSource",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless/dimVol/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    delayedNeutroSource_
    (
        IOobject
        (
            "delayedNeutroSource",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless/dimVol/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    scatteringSourceExtra_
    (
        IOobject
        (
            "scatteringSourceExtra",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless/dimVol/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    precursors_
    (
        mesh,
        xs_,
        liquidFuelTransport_,
        word::null,
        dimless/dimVol,
        eigenvalueNeutronics_
    )
{
    maxDeltaTFirstStepGuard_ = true;

    if (liquidFuel_)
    {
        createLiquidFuelTransport
        (
            neutronicsModels::liquidFuelTransport::options()
        );
    }

    forAll(flux_, fluxI)
    {
        flux_.set
        (
            fluxI,
            new volScalarField
            (
                IOobject
                (
                    "flux"+Foam::name(fluxI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                defaultFlux_
            )
        );
    }

    forAll(fluxStar_, fluxI)
    {
        fluxStar_.set
        (
            fluxI,
            new volScalarField
            (
                IOobject
                (
                    "fluxStar"+Foam::name(fluxI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                defaultFlux_
            )
        );
    }

    forAll(externalSourceFlux_, externalSourceFluxI)
    {
        externalSourceFlux_.set
        (
            externalSourceFluxI,
            new volScalarField
            (
                IOobject
                (
                    "externalSourceFlux"+Foam::name(externalSourceFluxI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    externalSourceNeutronics_
                  ? IOobject::AUTO_WRITE
                  : IOobject::NO_WRITE
                ),
                defaultExternalSourceFlux_
            )
        );
    }

    oneGroupFlux_ *= 0.0;
    forAll(flux_, energyI)
    {
        oneGroupFlux_ += flux_[energyI];
    }

    // Delayed neutron source of the initial precursors
    updateDelayedSource();
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::diffusionNeutronics::correctPhysics()
{
    // Compute old power (for adaptive time step setting)
    pTotOld_ = power();

    residual_=0;

    Info<< "Solving neutronics" << endl;

    // Correct XS fields
    xs_.correct();

    const PtrList<volScalarField>& sigmaPow = xs_.sigmaPow();
    const volScalarField& fuelFraction = xs_.fuelFraction();
    const volScalarField& secondaryPowerVolumeFraction =
        xs_.secondaryPowerVolumeFraction();
    const volScalarField& fractionToSecondaryPower =
        xs_.fractionToSecondaryPower();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    // Read solver parameters from fvSolution
    const dictionary& neutronTransport =
        mesh_.solutionDict().subDict("neutronTransport");

    readControls(neutronTransport);
    scalar neutronIterationResidual =
        neutronTransport.getOrDefault<scalar>
        (
            "neutronIterationResidual",
            0.00001
        );
    label maxNeutronIterations =
        neutronTransport.getOrDefault<label>("maxNeutronIterations", 10);

    // Correct flux with discontinuity factors
    forAll(flux_, energyI)
    {
        flux_[energyI] = fluxStar_[energyI] / discFactor[energyI];
    }

    // Compute total power
    scalar pTot(1.0);

    if
    (
        eigenvalueNeutronics_ &&
        (mesh_.time().timeIndex() - mesh_.time().startTimeIndex()) == 1
    )
    {
        pTot = power();
        normalise(pTot);
        pTot = power();
    }

    // Update mapped fields
    if (liquidFuel_)
    {
        liquidFuelFields().correctFlux();
        liquidFuelFields().correctDiffusivity(xs_.ScNo(), rhoCool_);
    }
    updateFissionSource();
    updatePrecursors();

    if (!eigenvalueNeutronics_)
    {
        if (integralPredictor_)
        {
            integralPredictor();
        }
        if (implicitPredictor_)
        {
            implicitPredictor();
        }
    }

    label neutroIter = 0;

    assembleGroupMatrices();

    scalar neutroResidual = 0.0;

    do
    {
        Info<< "Neutron iteration no:  " << neutroIter << nl << endl;

        solveGroups(neutroResidual);

        updatePrecursors();

        neutroIter++;

        Info<< "neutroResidual (neutroIter: " << neutroIter << "): "
            << neutroResidual << endl;
    }
    while
    (
        (neutroResidual > neutronIterationResidual) &&
        (neutroIter < maxNeutronIterations) &&
        !eigenvalueNeutronics_
    );

    // The group operators are needed only by the inner iterations
    groupMatrices_.clear();

    // Reset and compute power density field
    powerDensity_ *= 0.0;
    forAll(flux_, energyI)
    {
        powerDensity_ += flux_[energyI] * sigmaPow[energyI];
    }

    pTot = power();

    Info<< "power: " << pTot << nl
        << "Final neutroResidual at neutroIter no "
        << neutroIter << ": "  << neutroResidual
        << " - pow:" << pTot
        << endl;

    // Determine power densities
    secondaryPowerDensity_ =
        powerDensity_ / max(secondaryPowerVolumeFraction, SMALL)
      * fractionToSecondaryPower;
    powerDensity_ /=
        max(fuelFraction, SMALL) * (1.0 - fractionToSecondaryPower);

    if (eigenvalueNeutronics_)
    {
        updateKeff(pTot);

        normalise(pTot);
        xs_.adjustDiscFactors(fluxStar_);
    }

    // Output the integrated power in reactor state
    reactorState_.set("power", pTot);

    residual_ = max(residual_, neutroResidual);

    // Reset and compute one group field
    oneGroupFlux_ *= 0.0;
    forAll(flux_, energyI)
    {
        oneGroupFlux_ += flux_[energyI];
    }
}


// ************************************************************************* //
