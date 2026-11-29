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

#include "SP3Neutronics.H"
#include "zeroGradientFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"
#include "fvm.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(SP3Neutronics, 0);

    addToRunTimeSelectionTable
    (
        solver,
        SP3Neutronics,
        dynamicFvMesh
    );
}
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::solvers::SP3Neutronics::readControls
(
    const dictionary& neutronTransport
)
{
    integralPredictor_ =
        neutronTransport.getOrDefault("integralPredictor", false);
    implicitPredictor_ =
        neutronTransport.getOrDefault("implicitPredictor", false);
}


void Foam::solvers::SP3Neutronics::updateFissionSource()
{
    const PtrList<volScalarField>& nuSigmaEff = xs_.nuSigmaEff();

    #include "initializeNeutroSource.H"
}


void Foam::solvers::SP3Neutronics::updateDelayedSource()
{
    precursors_.weightedSum(xs_.lambda(), delayedNeutroSource_);
}


void Foam::solvers::SP3Neutronics::updateScatteringSource
(
    const label energyI
)
{
    const List<List<PtrList<volScalarField>>>& sigmaFromToP =
        xs_.sigmaFromTo();
    const List<PtrList<volScalarField>>& sigmaFromTo = sigmaFromToP[0];

    #include "calcScatteringSource.H"
}


void Foam::solvers::SP3Neutronics::updatePrecursors()
{
    precursors_.correct(neutroSource_, keff_);

    updateDelayedSource();
}


Foam::tmp<Foam::volScalarField> Foam::solvers::SP3Neutronics::scalarFlux
(
    const label energyI
) const
{
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    return
        (fluxStar_[energyI] - fluxStar2_[energyI] * 2.0)
      / discFactor[energyI];
}


void Foam::solvers::SP3Neutronics::normalise(const scalar pTot)
{
    forAll(fluxStar_, energyI)
    {
        fluxStar_[energyI] *= pTarget_/pTot;
        fluxStar2_[energyI] *= pTarget_/pTot;
        flux_[energyI] = scalarFlux(energyI);
    }
}


void Foam::solvers::SP3Neutronics::assembleGroupMatrices()
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    groupMatrices_.resize(xs_.energyGroups());

    forAll(groupMatrices_, energyI)
    {
        Dalbedo() = D[energyI];
        fluxStarAlbedo() = fluxStar2_[energyI];
        groupMatrices_.set
        (
            energyI,
            new fvMatrix<scalar>
            (
                fvm::ddt
                (
                    (1-eigenvalueNeutronics_)*IV[energyI]/discFactor[energyI],
                    fluxStar_[energyI]
                )
              - fvm::laplacian
                (
                    D[energyI]/discFactor[energyI],
                    fluxStar_[energyI]
                )
              + fvm::Sp
                (
                    sigmaRemoval[energyI]/discFactor[energyI],
                    fluxStar_[energyI]
                )
            )
        );
    }
}


void Foam::solvers::SP3Neutronics::solveGroups(scalar& neutroResidual)
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const List<List<PtrList<volScalarField>>>& sigmaFromToP =
        xs_.sigmaFromTo();
    const List<PtrList<volScalarField>>& sigmaFromTo = sigmaFromToP[0];
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const PtrList<volScalarField>& chiDelayed = xs_.chiDelayed();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    neutroResidual = 0.0;

    forAll(flux_, energyI)
    {
        // Zeroth moment. The albedoSP3 patches of fluxStar<g> read Dalbedo
        // and fluxStarAlbedo: D and the second moment of the group
        Dalbedo() = D[energyI];
        fluxStarAlbedo() = fluxStar2_[energyI];

        updateScatteringSource(energyI);

        fvMatrix<scalar> neutroEq
        (
            groupMatrices_[energyI]
          - neutroSource_*(1.0-BetaTot)*chiPrompt[energyI]/keff_
          - delayedNeutroSource_*chiDelayed[energyI]
          - scatteringSourceExtra_
          - (
                sigmaRemoval[energyI]
               *(fluxStar2_[energyI]/discFactor[energyI])
               *2.0
            )
          - fvc::ddt
            (
                (1-eigenvalueNeutronics_)*IV[energyI]/discFactor[energyI],
                fluxStar2_[energyI]
            )*2.0
        );

        scalar initRes = neutroEq.solve().max().initialResidual();
        neutroResidual = max(neutroResidual,initRes);

        Info<< "neutro Residual = " << initRes << nl << endl;

        residual_=max(residual_, neutroEq.solve().max().initialResidual());

        // Second moment. Its albedoSP3 patches read the zeroth moment and
        // 3/(7 Sigma_t), with Sigma_t = removal + in-group scattering
        fluxStarAlbedo() = fluxStar_[energyI];
        Dalbedo() =
            1.0/(sigmaRemoval[energyI]+sigmaFromTo[energyI][energyI])
           *3.0/7.0;
        fvMatrix<scalar>  neutroEq2
        (
            fvm::ddt
            (
                (1-eigenvalueNeutronics_)*IV[energyI]/discFactor[energyI]*3.0,
                fluxStar2_[energyI]
            )
          - fvm::laplacian
            (
                (
                    discFactor[energyI]
                   /(sigmaRemoval[energyI]+sigmaFromTo[energyI][energyI])
                   *3.0/7.0
                ),
                fluxStar2_[energyI]
            )
          + fvm::Sp
            (
                (
                    (sigmaRemoval[energyI]+sigmaFromTo[energyI][energyI])
                   *5.0/3.0
                  + (sigmaRemoval[energyI]*4.0/3.0)
                ),
                fluxStar2_[energyI]
            )
          - (sigmaRemoval[energyI]*(fluxStar_[energyI]/discFactor[energyI]))
           *2.0/3.0
          + neutroSource_*(1.0-BetaTot)*chiPrompt[energyI]/keff_*2.0/3.0
          + delayedNeutroSource_*chiDelayed[energyI]*2.0/3.0
          + scatteringSourceExtra_*2.0/3.0
          - fvc::ddt
            (
                (1-eigenvalueNeutronics_)*IV[energyI]/discFactor[energyI],
                fluxStar_[energyI]
            )*2.0/3.0
        );

        initRes = neutroEq2.solve().max().initialResidual();
        neutroResidual = max(neutroResidual,initRes);
        residual_=max(residual_, neutroEq2.solve().max().initialResidual());

        flux_[energyI] = scalarFlux(energyI);
        flux_[energyI].correctBoundaryConditions();
    }
}


void Foam::solvers::SP3Neutronics::updateKeff(const scalar pTot)
{
    #include "calcKeff.H"
}


void Foam::solvers::SP3Neutronics::integralPredictor()
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    #include "integralPredictorSP3.H"
}


void Foam::solvers::SP3Neutronics::implicitPredictor()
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

    #include "implicitPredictorSP3.H"
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::SP3Neutronics::SP3Neutronics
(
    dynamicFvMesh& mesh
)
:
    neutronics(mesh, true),
    xs_(mesh),
    flux_(xs_.energyGroups()),
    fluxStar_(xs_.energyGroups()),
    fluxStar2_(xs_.energyGroups()),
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
    defaultFlux2_
    (
        IOobject
        (
            "defaultFlux2",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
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
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimensionSet(0,-3,-1,0,0,0,0), 0.0),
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
        dimensionedScalar("", dimensionSet(0,-3,-1,0,0,0,0), 0.0),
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

    forAll(fluxStar2_, fluxI)
    {
        fluxStar2_.set
        (
            fluxI,
            new volScalarField
            (
                IOobject
                (
                    "fluxStar2"+Foam::name(fluxI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                defaultFlux2_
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

void Foam::solvers::SP3Neutronics::correctPhysics()
{
    pTotOld_ = power();

    residual_ = 0;

    Info<< "Solving neutronics" << endl;

    // Correct XS fields
    xs_.correct();

    const PtrList<volScalarField>& sigmaPow = xs_.sigmaPow();
    const volScalarField& fuelFraction = xs_.fuelFraction();
    const volScalarField& secondaryPowerVolumeFraction =
        xs_.secondaryPowerVolumeFraction();
    const volScalarField& fractionToSecondaryPower =
        xs_.fractionToSecondaryPower();

    // Read solver parameters from fvSolution
    const dictionary& neutronTransport =
        mesh_.solutionDict().subDict("neutronTransport");

    readControls(neutronTransport);

    // The Aitken extrapolation of diffusion/include/aitkenAcceleration.H
    // rescales fluxStar and then sets flux = fluxStar/discFactor, the
    // diffusion relation; SP3 uses flux = (fluxStar - 2 fluxStar2)/discFactor.
    // Before the Aitken integrals were kept across inner iterations the
    // extrapolation was never applied, so it stays off for SP3 until an SP3
    // version exists. The warning stays in this function, which it names.
    if
    (
        neutronTransport.getOrDefault("aitkenAcceleration", false)
     && mesh_.time().timeIndex() == mesh_.time().startTimeIndex() + 1
    )
    {
        WarningInFunction
            << "aitkenAcceleration is not implemented for SP3Neutronics"
            << " and is ignored" << endl;
    }

    scalar neutronIterationResidual =
        neutronTransport.getOrDefault<scalar>
        (
            "neutronIterationResidual",
            0.00001
        );
    label maxNeutronIterations =
        neutronTransport.getOrDefault<label>("maxNeutronIterations", 10);

    forAll(flux_, energyI)
    {
        flux_[energyI] = scalarFlux(energyI);
    }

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

    // SP3 applies no Aitken extrapolation: the inner-iteration line prints 0
    const label aitkenIterNo = 0;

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
            << neutroResidual << " after Aitken no: " << aitkenIterNo
            << endl;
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
