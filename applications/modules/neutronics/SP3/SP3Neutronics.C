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

#include "SP3Neutronics.H"
#include "groupFields.H"
#include "addToRunTimeSelectionTable.H"
#include "fvm.H"
#include "fvc.H"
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
    readAccelerationControls(neutronTransport);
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


void Foam::solvers::SP3Neutronics::updateFluxes()
{
    forAll(flux_, energyI)
    {
        flux_[energyI] = scalarFlux(energyI);
    }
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


void Foam::solvers::SP3Neutronics::setAlbedoFields(const label energyI)
{
    Dalbedo() = xs_.D()[energyI];
    fluxStarAlbedo() = fluxStar2_[energyI];
}


Foam::tmp<Foam::fvMatrix<Foam::scalar>>
Foam::solvers::SP3Neutronics::groupOperator(const label energyI) const
{
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    return
    (
        fvm::ddt(timeCoefficient(energyI), fluxStar_[energyI])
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
    );
}


void Foam::solvers::SP3Neutronics::solveGroups(scalar& neutroResidual)
{
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const List<List<PtrList<volScalarField>>>& sigmaFromToP =
        xs_.sigmaFromTo();
    const List<PtrList<volScalarField>>& sigmaFromTo = sigmaFromToP[0];
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const PtrList<volScalarField>& chiDelayed = xs_.chiDelayed();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();
    const volScalarField& fissionSource = neutroSource();
    const volScalarField& delayedSource = delayedNeutroSource();
    const volScalarField& scatteringSource = scatteringSourceExtra();

    neutroResidual = 0.0;

    forAll(flux_, energyI)
    {
        // Zeroth moment. The albedoSP3 patches of fluxStar<g> read Dalbedo
        // and fluxStarAlbedo: D and the second moment of the group
        setAlbedoFields(energyI);

        updateScatteringSource(energyI);

        // Operator of the group: assembled now in eigenvalue mode, the one
        // of groupMatrices_ (copied) in transient mode
        const tmp<fvMatrix<scalar>> tgroupOperator
        (
            groupOperatorForSolve(energyI)
        );

        // Time coefficient of both moments [s/m]. The coefficients of the
        // group are used through const references: an operator applied to
        // a tmp itself would reuse (overwrite) its field
        const tmp<volScalarField> ttimeCoeff(timeCoefficient(energyI));
        const volScalarField& timeCoeff = ttimeCoeff();

        fvMatrix<scalar> neutroEq
        (
            tgroupOperator
          - fissionSource*(1.0-BetaTot)*chiPrompt[energyI]/keff_
          - delayedSource*chiDelayed[energyI]
          - scatteringSource
          - (
                sigmaRemoval[energyI]
               *(fluxStar2_[energyI]/discFactor[energyI])
               *2.0
            )
          - fvc::ddt
            (
                timeCoeff,
                fluxStar2_[energyI]
            )*2.0
        );

        scalar initRes = neutroEq.solve().max().initialResidual();
        neutroResidual = max(neutroResidual,initRes);

        Info<< "neutro Residual = " << initRes << nl << endl;

        residual_=max(residual_, neutroEq.solve().max().initialResidual());

        // Second moment, with the total cross section Sigma_t = removal +
        // in-group scattering: diffusion coefficient 3 discFactor/(7
        // Sigma_t) [m], removal coefficient 5 Sigma_t/3 + 4 sigmaRemoval/3
        // [1/m]
        const tmp<volScalarField> tsigmaTotal
        (
            sigmaRemoval[energyI]+sigmaFromTo[energyI][energyI]
        );
        const volScalarField& sigmaTotal = tsigmaTotal();
        const tmp<volScalarField> tD2
        (
            discFactor[energyI]/sigmaTotal*3.0/7.0
        );
        const volScalarField& D2 = tD2();
        const tmp<volScalarField> tsigmaR2
        (
            sigmaTotal*5.0/3.0 + (sigmaRemoval[energyI]*4.0/3.0)
        );
        const volScalarField& sigmaR2 = tsigmaR2();

        // Its albedoSP3 patches read the zeroth moment and 3/(7 Sigma_t)
        fluxStarAlbedo() = fluxStar_[energyI];
        Dalbedo() = 1.0/sigmaTotal*3.0/7.0;
        fvMatrix<scalar>  neutroEq2
        (
            fvm::ddt
            (
                timeCoeff*3.0,
                fluxStar2_[energyI]
            )
          - fvm::laplacian
            (
                D2,
                fluxStar2_[energyI]
            )
          + fvm::Sp
            (
                sigmaR2,
                fluxStar2_[energyI]
            )
          - (sigmaRemoval[energyI]*(fluxStar_[energyI]/discFactor[energyI]))
           *2.0/3.0
          + fissionSource*(1.0-BetaTot)*chiPrompt[energyI]/keff_*2.0/3.0
          + delayedSource*chiDelayed[energyI]*2.0/3.0
          + scatteringSource*2.0/3.0
          - fvc::ddt
            (
                timeCoeff,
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


void Foam::solvers::SP3Neutronics::printIterationResidual
(
    const label neutroIter,
    const scalar neutroResidual
) const
{
    // SP3 applies no Aitken extrapolation: the line prints 0
    const label aitkenIterNo = 0;

    Info<< "neutroResidual (neutroIter: " << neutroIter << "): "
        << neutroResidual << " after Aitken no: " << aitkenIterNo
        << endl;
}


void Foam::solvers::SP3Neutronics::printFinalResidual
(
    const label neutroIter,
    const scalar neutroResidual,
    const scalar pTot
) const
{
    Info<< "Final neutroResidual at neutroIter no " << neutroIter << ": "
        << neutroResidual << " - pow:" << pTot
        << endl;
}


void Foam::solvers::SP3Neutronics::integralPredictor()
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const volScalarField& BetaTot = xs_.BetaTot();
    const PtrList<volScalarField>& discFactor = xs_.discFactor();
    const volScalarField& neutroSource_ = neutroSource();
    const volScalarField& delayedNeutroSource_ = delayedNeutroSource();
    const volScalarField& scatteringSourceExtra_ = scatteringSourceExtra();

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
    const volScalarField& delayedNeutroSource_ = delayedNeutroSource();

    #include "implicitPredictorSP3.H"
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::SP3Neutronics::SP3Neutronics
(
    dynamicFvMesh& mesh
)
:
    spatialNeutronics(mesh, fieldOptions()),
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
    fluxStar2_(xs_.energyGroups())
{
    neutronicsModels::createGroupFields
    (
        fluxStar2_,
        "fluxStar2",
        defaultFlux2_
    );

    updateOneGroupFlux();
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::SP3Neutronics::correctPhysics()
{
    prepareCorrection();

    // The Aitken extrapolation of diffusion/include/aitkenAcceleration.H
    // rescales fluxStar and then sets flux = fluxStar/discFactor, the
    // diffusion relation; SP3 uses flux = (fluxStar - 2 fluxStar2)/discFactor.
    // Before the Aitken integrals were kept across inner iterations the
    // extrapolation was never applied, so it stays off for SP3 until an SP3
    // version exists. The warning stays in this function, which it names.
    if (aitkenAcceleration_ && firstTimeStep())
    {
        WarningInFunction
            << "aitkenAcceleration is not implemented for SP3Neutronics"
            << " and is ignored" << endl;
    }

    solveCorrection();
}


// ************************************************************************* //
