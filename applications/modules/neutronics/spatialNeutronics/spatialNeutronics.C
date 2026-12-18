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

#include "spatialNeutronics.H"
#include "groupFields.H"
#include "zeroGradientFvPatchFields.H"
#include "fvc.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(spatialNeutronics, 0);
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::autoPtr<Foam::volScalarField>
Foam::solvers::spatialNeutronics::newSourceField
(
    const fvMesh& mesh,
    const word& name,
    const bool create,
    const IOobject::writeOption writeOpt
)
{
    if (!create)
    {
        return autoPtr<volScalarField>();
    }

    return autoPtr<volScalarField>::New
    (
        IOobject
        (
            name,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            writeOpt
        ),
        mesh,
        dimensionedScalar("", dimless/dimVol/dimTime, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::solvers::spatialNeutronics::checkStoredScattering() const
{
    if (xs_.isLowMemory())
    {
        FatalIOErrorInFunction(static_cast<const dictionary&>(*this))
            << "isLowMemory true is supported only by SNNeutronics: "
            << type() << " reads the stored scattering cross sections,"
            << " which the cross sections do not create with isLowMemory."
            << " Set isLowMemory false or remove it" << nl
            << exit(FatalIOError);
    }
}


void Foam::solvers::spatialNeutronics::warnExternalSourceIgnored() const
{
    if (externalSourceNeutronics_)
    {
        WarningInFunction
            << "externalSourceNeutronics true is ignored by " << type()
            << ": the external neutron source is implemented only in"
            << " diffusionNeutronics and pointKinetics" << endl;
    }
}


void Foam::solvers::spatialNeutronics::weightedFluxSum
(
    const PtrList<volScalarField>& w,
    volScalarField& result
) const
{
    result *= 0.0;
    forAll(flux_, energyI)
    {
        result += w[energyI]*flux_[energyI];
    }
}


void Foam::solvers::spatialNeutronics::updateFissionSource()
{
    weightedFluxSum(xs_.nuSigmaEff(), neutroSource());
}


void Foam::solvers::spatialNeutronics::updateDelayedSource()
{
    precursors_.weightedSum(xs_.lambda(), delayedNeutroSource());
}


void Foam::solvers::spatialNeutronics::updateScatteringSource
(
    const label energyI,
    const bool transpose
)
{
    const List<List<PtrList<volScalarField>>>& sigmaFromToP =
        xs_.sigmaFromTo();
    const List<PtrList<volScalarField>>& sigmaFromTo = sigmaFromToP[0];
    volScalarField& scatteringSource = scatteringSourceExtra();

    scatteringSource *= 0.0;

    forAll(flux_, energyJ)
    {
        if (energyJ != energyI)
        {
            // Transfer from group energyJ to group energyI; the reverse
            // transfer for the adjoint
            const volScalarField& sigmaS =
                transpose
              ? sigmaFromTo[energyI][energyJ]
              : sigmaFromTo[energyJ][energyI];

            scatteringSource += sigmaS * flux_[energyJ];
        }
    }
}


void Foam::solvers::spatialNeutronics::updateLiquidFuelTransport()
{
    if (liquidFuel_)
    {
        liquidFuelFields().updatePrecursorFlux();
        liquidFuelFields().correctDiffusivity
        (
            xs_.ScNo(),
            ScNoTurbulent_,
            rhoCool_
        );
    }
}


void Foam::solvers::spatialNeutronics::readAccelerationControls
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
}


void Foam::solvers::spatialNeutronics::updateOneGroupFlux()
{
    oneGroupFlux_ *= 0.0;
    forAll(flux_, energyI)
    {
        oneGroupFlux_ += flux_[energyI];
    }
}


Foam::scalar Foam::solvers::spatialNeutronics::updatePowerDensities()
{
    const PtrList<volScalarField>& sigmaPow = xs_.sigmaPow();
    const volScalarField& fuelFraction = xs_.fuelFraction();
    const volScalarField& secondaryPowerVolumeFraction =
        xs_.secondaryPowerVolumeFraction();
    const volScalarField& fractionToSecondaryPower =
        xs_.fractionToSecondaryPower();

    // Reset and compute power density field
    powerDensity_ *= 0.0;
    forAll(flux_, energyI)
    {
        powerDensity_ += flux_[energyI] * sigmaPow[energyI];
    }

    // Total power from the sum over the groups just built: one reduction,
    // the same per-cell sums as power()
    const scalar pTot = gSumProd(mesh_.V(), powerDensity_.primitiveField());

    // Power per unit cell volume of the fuel and of the secondary material,
    // for the porous-medium regions
    cellPowerDensity_ = powerDensity_*(1.0 - fractionToSecondaryPower);
    secondaryCellPowerDensity_ = powerDensity_*fractionToSecondaryPower;

    // Split of the power: the fraction fractionToSecondaryPower to the
    // secondary structure, the rest to the fuel, each per unit volume of
    // its own material. The volume integral of the two power densities
    // times their volume fractions is then the total power. The fuel part
    // is multiplied by (1 - fractionToSecondaryPower) before the division
    // by the fuel fraction: with a fraction 0 the floats are those of the
    // division alone
    secondaryPowerDensity_ =
        powerDensity_ / max(secondaryPowerVolumeFraction, SMALL)
      * fractionToSecondaryPower;
    powerDensity_ *= (1.0 - fractionToSecondaryPower);
    powerDensity_ /= max(fuelFraction, SMALL);

    return pTot;
}


void Foam::solvers::spatialNeutronics::normalisePowerDensities
(
    const scalar pTot
)
{
    powerDensity_ *= pTarget_ / pTot;
    secondaryPowerDensity_ *= pTarget_ / pTot;
    cellPowerDensity_ *= pTarget_ / pTot;
    secondaryCellPowerDensity_ *= pTarget_ / pTot;
}


void Foam::solvers::spatialNeutronics::updateKeff(const scalar pTot)
{
    Info<< "Target power = " << pTarget_ << nl
        << nl
        << "keff_ previous = " << keff_ << nl
        << endl;

    // Compute keff
    keff_ *= pTot / pTarget_;

    // Limit keff to [0.1, 5], with a warning at every step that limits it.
    // The message has none of the substrings that scripts parse ("power",
    // "keff_ =")
    if (keff_ > 5.0)
    {
        WarningInFunction
            << "keff " << keff_ << " is outside [0.1, 5] and is set to 5"
            << endl;
        keff_ = 5.0;
    }
    else if (keff_ < 0.1)
    {
        WarningInFunction
            << "keff " << keff_ << " is outside [0.1, 5] and is set to 0.1"
            << endl;
        keff_ = 0.1;
    }

    Info<< "keff_ = " << keff_ << nl << endl;

    // keff_ is a copy of the reactorState entry: store the new value so
    // that reactorState is written with it
    reactorState_.set("keff", keff_);
}


Foam::tmp<Foam::fvMatrix<Foam::scalar>>
Foam::solvers::spatialNeutronics::groupOperatorForSolve
(
    const label energyI
) const
{
    if (assembleAtSolve())
    {
        return groupOperator(energyI);
    }

    return tmp<fvMatrix<scalar>>(groupMatrices_[energyI]);
}


Foam::tmp<Foam::volScalarField>
Foam::solvers::spatialNeutronics::timeCoefficient(const label energyI) const
{
    return
        (1-eigenvalueNeutronics_)*xs_.IV()[energyI]
       /xs_.discFactor()[energyI];
}


void Foam::solvers::spatialNeutronics::prepareCorrection()
{
    // Power at the start of the time step, for the time-step control (set
    // by the first call of the step)
    storeStepStartPower();

    residual_ = 0;

    Info<< "Solving neutronics" << endl;

    // Correct XS fields
    xs_.correct();

    // Read solver parameters from fvSolution
    const dictionary& neutronTransport =
        mesh_.solutionDict().subDict("neutronTransport");

    neutronIterationResidual_ =
        neutronTransport.getOrDefault<scalar>
        (
            "neutronIterationResidual",
            0.00001
        );
    maxNeutronIterations_ =
        neutronTransport.getOrDefault<label>("maxNeutronIterations", 10);

    readControls(neutronTransport);
}


void Foam::solvers::spatialNeutronics::solveCorrection()
{
    updateFluxes();

    // Eigenvalue mode: the fluxes of the previous call normalised to the
    // target power on the current cross sections and cell volumes, so that
    // updateKeff() takes the ratio of two powers on one operator (at the
    // first call of a run, the initial fluxes)
    if (eigenvalueNeutronics_)
    {
        normalise(power());
    }

    beforeIterations();

    updateMeshOrthogonality();

    assembleGroupMatrices();

    label neutroIter = 0;

    scalar neutroResidual = 0.0;

    do
    {
        printIterationStart(neutroIter);

        solveGroups(neutroResidual);

        // Residual of the call for the coupling loops: the largest initial
        // residual of all its inner iterations. That of the first one
        // measures how far the flux of the previous call (time step or
        // coupling iteration) is from the equations of this call; that of
        // the last one, the convergence of the inner iterations
        residual_ = max(residual_, neutroResidual);

        if (precursorsInIterations())
        {
            updatePrecursors();
        }

        neutroIter++;

        printIterationResidual(neutroIter, neutroResidual);
    }
    while
    (
        (neutroResidual > neutronIterationResidual_) &&
        (neutroIter < maxNeutronIterations_) &&
        !eigenvalueNeutronics_
    );

    // The group operators are needed only by the inner iterations
    groupMatrices_.clear();

    const scalar pTot = updatePowerDensities();

    // The log lines give the power before the normalisation (scripts parse
    // the lines "power:" and "pow:")
    printFinalResidual(neutroIter, neutroResidual, pTot);

    warnIterationLimit(neutroIter, neutroResidual);

    if (eigenvalueNeutronics_)
    {
        updateKeff(pTot);

        // Fluxes and power densities normalised to the target power, which
        // is then the power of the written fields and of reactorState
        normalise(pTot);
        normalisePowerDensities(pTot);
        adjustDiscFactors();

        writePower(pTarget_);
    }
    else
    {
        // Output the integrated power in reactor state
        writePower(pTot);
    }

    updateOneGroupFlux();

    endOfStep();
}


void Foam::solvers::spatialNeutronics::updateFluxes()
{
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    // Correct flux with discontinuity factors
    forAll(flux_, energyI)
    {
        flux_[energyI] = fluxStar_[energyI] / discFactor[energyI];
    }
}


void Foam::solvers::spatialNeutronics::normalise(const scalar pTot)
{
    const PtrList<volScalarField>& discFactor = xs_.discFactor();

    forAll(fluxStar_, energyI)
    {
        fluxStar_[energyI] *= pTarget_ / pTot;
        flux_[energyI] = fluxStar_[energyI] / discFactor[energyI];
    }
}


void Foam::solvers::spatialNeutronics::beforeIterations()
{
    // Update mapped fields
    updateLiquidFuelTransport();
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
}


void Foam::solvers::spatialNeutronics::setAlbedoFields(const label energyI)
{
    Dalbedo() = xs_.D()[energyI];
}


Foam::tmp<Foam::fvMatrix<Foam::scalar>>
Foam::solvers::spatialNeutronics::groupOperator(const label) const
{
    NotImplemented;

    return nullptr;
}


void Foam::solvers::spatialNeutronics::updateMeshOrthogonality()
{
    const surfaceVectorField& corr = mesh_.nonOrthCorrectionVectors();

    scalar maxCorr = gMax(mag(corr.primitiveField())());

    forAll(corr.boundaryField(), patchi)
    {
        const fvsPatchVectorField& pcorr = corr.boundaryField()[patchi];

        if (pcorr.coupled() && pcorr.size())
        {
            maxCorr = max(maxCorr, max(mag(pcorr)));
        }
    }

    nonOrthogonalMesh_ = (returnReduce(maxCorr, maxOp<scalar>()) > 1e-10);
}


void Foam::solvers::spatialNeutronics::assembleGroupMatrices()
{
    if (assembleAtSolve())
    {
        return;
    }

    groupMatrices_.resize(xs_.energyGroups());

    forAll(groupMatrices_, energyI)
    {
        setAlbedoFields(energyI);
        groupMatrices_.set(energyI, groupOperator(energyI));
    }
}


void Foam::solvers::spatialNeutronics::updatePrecursors()
{
    precursors_.correct(neutroSource(), keff_);

    updateDelayedSource();
}


bool Foam::solvers::spatialNeutronics::precursorsInIterations() const
{
    // In eigenvalue mode the fission source and keff do not change within
    // the call, so the equations are those solved by beforeIterations(): a
    // solid fuel would repeat its diagonal solve with the same values, a
    // liquid fuel restart its iterative transport solve from that result
    return !eigenvalueNeutronics_;
}


void Foam::solvers::spatialNeutronics::printIterationStart
(
    const label neutroIter
) const
{
    Info<< "Neutron iteration no:  " << neutroIter << nl << endl;
}


void Foam::solvers::spatialNeutronics::printIterationResidual
(
    const label neutroIter,
    const scalar neutroResidual
) const
{
    Info<< "neutroResidual (neutroIter: " << neutroIter << "): "
        << neutroResidual << endl;
}


void Foam::solvers::spatialNeutronics::printFinalResidual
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


void Foam::solvers::spatialNeutronics::warnIterationLimit
(
    const label neutroIter,
    const scalar neutroResidual
)
{
    // In transient mode the inner iterations stop before
    // maxNeutronIterations only when the residual is not above
    // neutronIterationResidual (the test of the loop); eigenvalue mode
    // makes one iteration per call. The residual is that of the linear
    // solves, the same on every processor
    if
    (
        eigenvalueNeutronics_
     || iterationLimitWarned_
     || !(neutroResidual > neutronIterationResidual_)
    )
    {
        return;
    }

    WarningInFunction
        << type() << ", region " << mesh_.name() << ", time "
        << mesh_.time().timeName() << ": the neutron iterations of the"
        << " call stopped at maxNeutronIterations (" << neutroIter
        << " iterations) with the residual " << neutroResidual
        << " above neutronIterationResidual " << neutronIterationResidual_
        << " (neutronTransport of fvSolution), so the fluxes of this call"
        << " are not converged. Increase maxNeutronIterations or reduce"
        << " deltaT. This warning is printed once per run: later calls that"
        << " stop at the limit show it only in their final residual line"
        << endl;

    iterationLimitWarned_ = true;
}


void Foam::solvers::spatialNeutronics::adjustDiscFactors()
{
    xs_.adjustDiscFactors(fluxStar_);
}


void Foam::solvers::spatialNeutronics::writePower(const scalar pTot)
{
    reactorState_.set("power", pTot);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::spatialNeutronics::spatialNeutronics
(
    dynamicFvMesh& mesh,
    const fieldOptions& opts
)
:
    neutronics(mesh, opts.albedo),
    xs_(mesh),
    defaultFlux_
    (
        IOobject
        (
            neutronicsModels::prefixedName(opts.prefix, "defaultFlux"),
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),
    flux_(xs_.energyGroups()),
    fluxStar_(opts.fluxStar ? xs_.energyGroups() : 0),
    neutroSourcePtr_
    (
        newSourceField(mesh, "neutroSource", opts.sources, opts.sourceWrite)
    ),
    delayedNeutroSourcePtr_
    (
        newSourceField
        (
            mesh,
            "delayedNeutroSource",
            opts.sources,
            opts.sourceWrite
        )
    ),
    scatteringSourceExtraPtr_
    (
        newSourceField
        (
            mesh,
            "scatteringSourceExtra",
            opts.scatteringSourceExtra,
            IOobject::NO_WRITE
        )
    ),
    precursors_
    (
        mesh,
        xs_,
        liquidFuelTransport_,
        opts.prefix,
        opts.precursorDims,
        eigenvalueNeutronics_
    ),
    groupMatrices_(),
    neutronIterationResidual_(0.00001),
    maxNeutronIterations_(10),
    ScNoTurbulent_(getOrDefault<scalar>("ScNoTurbulent", 1.0))
{
    // albedoSP3 face values of the default flux as they were read before
    // the condition kept its value entry; flux<g> and fluxStar<g> read from
    // their files keep their written face values
    neutronicsModels::evaluateAlbedoPatches(defaultFlux_);

    if (liquidFuel_)
    {
        // Default read and write options; the fluid region of the
        // precursor flux from the nuclearData registered by XS, else from
        // neutronicsProperties
        neutronicsModels::liquidFuelTransport::options transportOpts;
        transportOpts.fluidRegionName =
            readFluidRegionName
            (
                mesh.lookupObject<IOdictionary>("nuclearData"),
                *this
            );

        createLiquidFuelTransport(transportOpts);
    }

    neutronicsModels::createGroupFields
    (
        flux_,
        neutronicsModels::prefixedName(opts.prefix, "flux"),
        defaultFlux_
    );
    neutronicsModels::createGroupFields
    (
        fluxStar_,
        neutronicsModels::prefixedName(opts.prefix, "fluxStar"),
        defaultFlux_
    );

    if (opts.sources)
    {
        // Delayed neutron source of the initial precursors
        updateDelayedSource();
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar Foam::solvers::spatialNeutronics::power() const
{
    const PtrList<volScalarField>& sigmaPow = xs_.sigmaPow();

    // Per cell the sum over the groups (in group order) of flux*sigmaPow,
    // one loop per group without temporary fields, then the volume-weighted
    // sum over the cells with one reduction (the per-cell sums and the total
    // of updatePowerDensities())
    scalarField q(mesh_.nCells(), Zero);

    forAll(flux_, energyI)
    {
        const scalarField& phi = flux_[energyI].primitiveField();
        const scalarField& s = sigmaPow[energyI].primitiveField();

        forAll(q, celli)
        {
            q[celli] += phi[celli]*s[celli];
        }
    }

    return gSumProd(mesh_.V(), q);
}


void Foam::solvers::spatialNeutronics::correctPhysics()
{
    prepareCorrection();

    solveCorrection();
}


// ************************************************************************* //
