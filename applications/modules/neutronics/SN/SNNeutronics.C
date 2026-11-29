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

#include "SNNeutronics.H"
#include "zeroGradientFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"
#include "fvm.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(SNNeutronics, 0);

    addToRunTimeSelectionTable
    (
        solver,
        SNNeutronics,
        dynamicFvMesh
    );
}
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::solvers::SNNeutronics::updateFissionSource()
{
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();

    #include "initializeNeutroSource.H"
}


void Foam::solvers::SNNeutronics::updateDelayedSource()
{
    precursors_.weightedSum(xs_.lambda(), delayedNeutroSource_);
}


void Foam::solvers::SNNeutronics::updatePrecursors()
{
    precursors_.correct(neutroSource_, keff_);

    updateDelayedSource();
}


void Foam::solvers::SNNeutronics::updateScalarFluxes()
{
    const scalarField& weights = quadrature_.weights();

    forAll(flux_, energyI)
    {
        flux_[energyI] *= 0.0;
        forAll(angularFlux_[energyI], directionI)
        {
            flux_[energyI] +=
                angularFlux_[energyI][directionI] * weights[directionI];
        }
    }

    oneGroupFlux_ *= 0.0;
    forAll(flux_, energyI)
    {
        oneGroupFlux_ += flux_[energyI];
    }
}


void Foam::solvers::SNNeutronics::updateScalarFlux(const label energyI)
{
    const scalarField& weights = quadrature_.weights();

    flux_[energyI] *= 0.0;
    forAll(angularFlux_[energyI], directionI)
    {
        flux_[energyI] +=
            angularFlux_[energyI][directionI] * weights[directionI];
    }
}


void Foam::solvers::SNNeutronics::normalise(const scalar pTot)
{
    forAll(flux_, energyI)
    {
        flux_[energyI] *= pTarget_ / pTot;
        forAll(angularFlux_[energyI], directionI)
        {
            angularFlux_[energyI][directionI] *= pTarget_ / pTot;
        }
    }
}


void Foam::solvers::SNNeutronics::solveGroups(scalar& neutroResidual)
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const PtrList<volScalarField>& chiDelayed = xs_.chiDelayed();

    neutroResidual = 0.0;

    forAll(flux_, energyI)
    {
        scatteringSource_.prepareGroup(energyI, keff_);
        scalar innerResidual = 0.0;
        label innerIter = 0;

        do
        {
            innerResidual = 0.0;
            forAll(angularFlux_[energyI], directionI)
            {
                scatteringSource_.updateIntraSource
                (
                    energyI,
                    directionI,
                    keff_
                );
                facePhi_ = facePhis_[directionI];

                scalar localResidual = solve
                (
                    fvm::ddt
                    (
                        (1-eigenvalueNeutronics_)*IV[energyI],
                        angularFlux_[energyI][directionI]
                    )
                  + fvm::div
                    (
                        facePhi_,
                        angularFlux_[energyI][directionI],
                        "div(facePhi_,angularFlux_)"
                    )
                  + fvm::Sp
                    (
                        sigmaRemoval[energyI]
                      + scatteringSource_.selfScattering(energyI),
                        angularFlux_[energyI][directionI]
                    )
                ==
                    scatteringSource_.extraSource(directionI)
                  + scatteringSource_.intraSource(directionI)
                  + delayedNeutroSource_ * chiDelayed[energyI]
                ).max().initialResidual();

                innerResidual = max(innerResidual, localResidual);
                neutroResidual = max(neutroResidual, localResidual);
                residual_ = max(residual_, localResidual);
            }

            updateScalarFlux(energyI);
            innerIter++;
        }
        while
        (
            (innerResidual > (neutroResidual*innToOutTolerance_))
         && (innerIter < maxInnerIter_)
        );

        scatteringSource_.clear();
    }
}


void Foam::solvers::SNNeutronics::updateKeff(const scalar pTot)
{
    #include "calcKeff.H"
}


void Foam::solvers::SNNeutronics::aitkenAccelerationEigenvalue()
{
    #include "aitkenAccelerationEigenvalue.H"
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::SNNeutronics::SNNeutronics
(
    dynamicFvMesh& mesh
)
:
    neutronics(mesh, false),
    xs_(mesh),
    quadrature_(mesh, xs_.legendreMoments()),
    facePhi_("facePhi",vector(1, 0, 0) & mesh_.Sf()),
    facePhis_(quadrature_.size()),
    angularFlux_(xs_.energyGroups()),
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
    flux_(xs_.energyGroups()),
    neutroSource_
    (
        IOobject
        (
            "neutroSource",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimensionSet(0,-3,-1,0,0,0,0), 0.0),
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
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimensionSet(0,-3,-1,0,0,0,0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    scatteringSource_(xs_, quadrature_, flux_, angularFlux_),
    keff0_(0.0),
    keff1_(0.0),
    keff2_(0.0),
    aitkenIterCounter_(0),
    aitkenIterNo_(0),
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
    if (liquidFuel_)
    {
        createLiquidFuelTransport
        (
            neutronicsModels::liquidFuelTransport::options()
        );
    }

    forAll(angularFlux_, energyI)
    {
        angularFlux_[energyI].setSize(quadrature_.size());
        forAll(angularFlux_[energyI], directionI)
        {
            angularFlux_[energyI].set
            (
                directionI,
                new volScalarField
                (
                    IOobject
                    (
                        "angularFlux_"+Foam::name(energyI)
                      + "_"+Foam::name(directionI),
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::READ_IF_PRESENT,
                        IOobject::AUTO_WRITE
                    ),
                    defaultFlux_
                )
            );
        }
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

    // Delayed neutron source of the initial precursors (SN does not sum
    // oneGroupFlux_ here, unlike the other spatial solvers)
    updateDelayedSource();

    forAll(facePhis_, directionI)
    {
        facePhis_.set
        (
            directionI,
            new surfaceScalarField
            (
                "",
                quadrature_.directions()[directionI] & mesh_.Sf()
            )
        );
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::SNNeutronics::correctPhysics()
{
    pTotOld_ = power();

    residual_ = 0;

    Info<< "Solving neutronics" << endl;

    // Correct XS fields
    xs_.correct();

    // "Set XS fields... Done" around the XS references, as before
    Info<< "Set XS fields... ";

    const PtrList<volScalarField>& sigmaPow = xs_.sigmaPow();
    const volScalarField& fuelFraction = xs_.fuelFraction();
    const volScalarField& secondaryPowerVolumeFraction =
        xs_.secondaryPowerVolumeFraction();
    const volScalarField& fractionToSecondaryPower =
        xs_.fractionToSecondaryPower();

    Info<< "Done" << endl;

    // Read solver parameters from fvSolution
    const dictionary& neutronTransport =
        mesh_.solutionDict().subDict("neutronTransport");

    aitkenAccelerationEigenvalue_ =
        neutronTransport.getOrDefault("aitkenAccelerationEigenvalue", false);

    scalar neutronIterationResidual =
        neutronTransport.getOrDefault<scalar>
        (
            "neutronIterationResidual",
            0.00001
        );

    label maxNeutronIterations =
        neutronTransport.getOrDefault<label>("maxNeutronIterations", 10);

    innToOutTolerance_ =
        neutronTransport.getOrDefault<scalar>("innToOutTolerance", 0.01);

    maxInnerIter_ = neutronTransport.getOrDefault<label>("maxInnerIter", 3);

    if (aitkenAccelerationEigenvalue_)
    {
        aitkenAccelerationEigenvalue();
    }

    // Update mapped fields
    if (liquidFuel_)
    {
        liquidFuelFields().correctFlux();
        liquidFuelFields().correctDiffusivity(xs_.ScNo(), rhoCool_);
    }

    updateScalarFluxes();
    scalar pTot(power());
    updateFissionSource();
    updatePrecursors();

    if
    (
        eigenvalueNeutronics_ &&
        (mesh_.time().timeIndex() - mesh_.time().startTimeIndex()) == 1
    )
    {
        normalise(pTot);
    }
    updateScalarFluxes();

    label neutroIter = 0;

    scalar neutroResidual = 0.0;

    do
    {
        Info<< nl << "Neutron iteration no:  " << neutroIter << endl;

        solveGroups(neutroResidual);

        neutroIter++;

        Info<< "neutroResidual (neutroIter: " << neutroIter << "): "
            << neutroResidual << " after Aitken no: " << aitkenIterNo_
            << endl;
    }
    while
    (
        (neutroResidual > neutronIterationResidual) &&
        (neutroIter < maxNeutronIterations) &&
        !eigenvalueNeutronics_
    );

    updateScalarFluxes();

    powerDensity_ *= 0.0;
    forAll(flux_, energyI)
    {
        powerDensity_ += flux_[energyI] * sigmaPow[energyI];
    }

    pTot = power();

    Info<< "Final neutroResidual at neutroIter no " << neutroIter << ": "
        << neutroResidual << " - pow:" << pTot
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
    }

    // Output the integrated power in reactor state
    reactorState_.set("power", pTot);

    residual_ = max(residual_, neutroResidual);
}


// ************************************************************************* //
