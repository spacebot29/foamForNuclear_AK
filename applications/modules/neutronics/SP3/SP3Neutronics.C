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

    // Integrals of the zeroth moments over the last Aitken iterations.
    // They must persist across the inner iterations of the call
    aitken_.reset(xs_.energyGroups());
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


void Foam::solvers::SP3Neutronics::checkTotalCrossSection
(
    const label energyI,
    const volScalarField& sigmaTotal
)
{
    const scalarField& sigmaT = sigmaTotal.primitiveField();

    // Every processor takes part in each reduction and takes the same
    // decision, so that all stop or warn together
    const scalar minSigmaT(gMin(sigmaT));

    if (minSigmaT > 0)
    {
        return;
    }

    // Sigma_t = 0 makes the second-moment coefficients infinite (void); a
    // negative Sigma_t, from cross sections extrapolated outside the states
    // of nuclearData, makes them negative but finite
    label nZero(0);
    label nNegative(0);
    for (const scalar s : sigmaT)
    {
        if (s == 0)
        {
            nZero++;
        }
        else if (s < 0)
        {
            nNegative++;
        }
    }
    reduce(nZero, sumOp<label>());
    reduce(nNegative, sumOp<label>());

    const bool zero(nZero > 0);

    if (!zero && (nNegative == 0 || negativeSigmaTWarned_[energyI]))
    {
        return;
    }

    // Cell zones that hold a cell where Sigma_t is 0 (error) or negative
    // (warning)
    DynamicList<word> zoneNames;
    for (const cellZone& zone : mesh_.cellZones())
    {
        bool found(false);
        for (const label celli : zone)
        {
            if (zero ? sigmaT[celli] == 0 : sigmaT[celli] < 0)
            {
                found = true;
                break;
            }
        }

        if (returnReduceOr(found))
        {
            zoneNames.append(zone.name());
        }
    }

    if (zero)
    {
        FatalErrorInFunction
            << "The total cross section of energy group " << energyI
            << " (sigmaRemoval plus the in-group term of scatteringMatrixP0)"
            << " is 0 in " << nZero << " cells of region " << mesh_.name()
            << ", in the cell zones " << flatOutput(zoneNames) << ". The"
            << " second-moment equation of SP3 divides by it (diffusion"
            << " coefficient 3/(7 Sigma_t)), so SP3 is not valid in void:"
            << " give these zones a positive total cross section in"
            << " nuclearData, or use SNNeutronics" << exit(FatalError);
    }

    negativeSigmaTWarned_[energyI] = true;

    WarningInFunction
        << "The total cross section of energy group " << energyI
        << " (sigmaRemoval plus the in-group term of scatteringMatrixP0) is"
        << " negative in " << nNegative << " cells of region "
        << mesh_.name() << " (minimum " << minSigmaT << " 1/m), in the cell"
        << " zones " << flatOutput(zoneNames) << ", so that the"
        << " second-moment diffusion coefficient 3/(7 Sigma_t) is negative"
        << " there (" << 3.0/(7.0*minSigmaT) << " m at the minimum). Likely"
        << " cause: cross sections extrapolated outside the states of"
        << " nuclearData, for example rhoCool or TFuel not mapped before the"
        << " first solve. The solver goes on; this warning is printed once"
        << " per group and run" << endl;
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


void Foam::solvers::SP3Neutronics::setSecondMomentAlbedoFields
(
    const label energyI,
    const volScalarField& sigmaTotal
)
{
    fluxStarAlbedo() = fluxStar_[energyI];
    Dalbedo() = 1.0/sigmaTotal*3.0/7.0;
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


bool Foam::solvers::SP3Neutronics::assembleAtSolve() const
{
    return eigenvalueNeutronics_ || zerothMomentAlbedo_;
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

    if (aitkenAcceleration_)
    {
        aitkenAcceleration();
    }

    forAll(flux_, energyI)
    {
        // Zeroth moment. The albedoSP3 patches of fluxStar<g> read Dalbedo
        // and fluxStarAlbedo: D and the second moment of the group
        setAlbedoFields(energyI);

        updateScatteringSource(energyI);

        // Operator of the group: assembled now in eigenvalue mode and with
        // albedoSP3 patches (assembleAtSolve()), the one of groupMatrices_
        // (copied) otherwise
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

        // One solve of each moment per group and inner iteration. Its
        // initial residual measures the convergence of the inner iterations
        // (as in diffusionNeutronics::solveGroups())
        const scalar initRes = neutroEq.solve().max().initialResidual();
        neutroResidual = max(neutroResidual, initRes);

        Info<< "neutro Residual = " << initRes << nl << endl;

        // Second moment, with the total cross section Sigma_t = removal +
        // in-group scattering. As in the zeroth-moment equation, every term
        // in the moments times the discontinuity factor is divided by the
        // factor: diffusion coefficient 3/(7 Sigma_t discFactor) [m],
        // removal coefficient (5 Sigma_t/3 + 4 sigmaRemoval/3)/discFactor
        // [1/m]. With discFactor 1 the floats are those of the
        // coefficients without the factor
        const tmp<volScalarField> tsigmaTotal
        (
            sigmaRemoval[energyI]+sigmaFromTo[energyI][energyI]
        );
        const volScalarField& sigmaTotal = tsigmaTotal();
        checkTotalCrossSection(energyI, sigmaTotal);
        const tmp<volScalarField> tD2
        (
            1.0/(sigmaTotal*discFactor[energyI])*3.0/7.0
        );
        const volScalarField& D2 = tD2();
        const tmp<volScalarField> tsigmaR2
        (
            (sigmaTotal*5.0/3.0 + (sigmaRemoval[energyI]*4.0/3.0))
           /discFactor[energyI]
        );
        const volScalarField& sigmaR2 = tsigmaR2();

        // Its albedoSP3 patches read the zeroth moment and 3/(7 Sigma_t)
        setSecondMomentAlbedoFields(energyI, sigmaTotal);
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

        neutroResidual =
            max(neutroResidual, neutroEq2.solve().max().initialResidual());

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
    Info<< "neutroResidual (neutroIter: " << neutroIter << "): "
        << neutroResidual << " after Aitken no: " << aitken_.no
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


void Foam::solvers::SP3Neutronics::adjustDiscFactors()
{
    if (!xs_.adjustsDiscFactors())
    {
        return;
    }

    // The scalar flux is (fluxStar - 2 fluxStar2)/discFactor, so the
    // counterpart of the fluxStar of diffusion is fluxStar - 2 fluxStar2.
    // fluxStar alone would match the zone integrals of the flux plus twice
    // the second moment to integralFlux
    PtrList<volScalarField> fluxTimesDiscFactor(fluxStar_.size());
    forAll(fluxTimesDiscFactor, energyI)
    {
        fluxTimesDiscFactor.set
        (
            energyI,
            new volScalarField
            (
                fluxStar_[energyI] - fluxStar2_[energyI]*2.0
            )
        );
    }

    xs_.adjustDiscFactors(fluxTimesDiscFactor);
}


void Foam::solvers::SP3Neutronics::integralPredictor()
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& D = xs_.D();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const List<List<PtrList<volScalarField>>>& sigmaFromToP =
        xs_.sigmaFromTo();
    const List<PtrList<volScalarField>>& sigmaFromTo = sigmaFromToP[0];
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


void Foam::solvers::SP3Neutronics::aitkenAcceleration()
{
    label& aitkenIterCounter = aitken_.counter;
    label& aitkenIterNo = aitken_.no;
    bool& aitkenYesNo = aitken_.yesNo;
    scalarList& integralFlux0 = aitken_.i0;
    scalarList& integralFlux1 = aitken_.i1;
    scalarList& integralFlux2 = aitken_.i2;

    #include "aitkenAccelerationSP3.H"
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
    fluxStar2_(xs_.energyGroups()),
    negativeSigmaTWarned_(xs_.energyGroups(), false),
    zerothMomentAlbedo_(false)
{
    checkStoredScattering();
    warnExternalSourceIgnored();

    // "fluxStar2" + g is the name of fluxStar<g + 20>: with 21 or more groups
    // the second moments are fluxStar2nd<g> (names of 20 groups or fewer
    // kept). No name may end in "_<digits>": OpenFOAM names the old time of
    // a field <name>_0 and stores no old time for a field so named
    const bool fluxStar2ndNames = xs_.energyGroups() > 20;

    if (fluxStar2ndNames)
    {
        WarningInFunction
            << xs_.energyGroups() << " energy groups: the second-moment"
            << " fields are named fluxStar2nd<g> (fluxStar2nd0, fluxStar2nd1,"
            << " ...) instead of fluxStar2<g>, which with 21 or more groups"
            << " are names of the zeroth moments fluxStar<g + 20>. Initial and"
            << " restart files of the second moments use the names"
            << " fluxStar2nd<g>" << endl;
    }

    neutronicsModels::createGroupFields
    (
        fluxStar2_,
        fluxStar2ndNames ? "fluxStar2nd" : "fluxStar2",
        defaultFlux2_
    );

    // "albedoSP3" is the type name of albedoSP3FvPatchField
    // (src/fvPatchFields), a library that the module does not link. The
    // decision is reduced over the processors
    bool albedo = false;
    for (const volScalarField& fluxStar : fluxStar_)
    {
        for (const fvPatchScalarField& pf : fluxStar.boundaryField())
        {
            albedo = albedo || (pf.type() == "albedoSP3");
        }
    }
    zerothMomentAlbedo_ = returnReduceOr(albedo);

    updateOneGroupFlux();
}


// ************************************************************************* //
