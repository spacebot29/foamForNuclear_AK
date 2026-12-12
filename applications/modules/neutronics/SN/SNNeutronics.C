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

#include "SNNeutronics.H"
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

Foam::solvers::spatialNeutronics::fieldOptions
Foam::solvers::SNNeutronics::SNFields()
{
    fieldOptions opts;
    opts.sourceWrite = IOobject::AUTO_WRITE;
    opts.fluxStar = false;
    opts.scatteringSourceExtra = false;
    opts.albedo = false;

    return opts;
}


void Foam::solvers::SNNeutronics::updateScalarFluxes()
{
    forAll(flux_, energyI)
    {
        updateScalarFlux(energyI);
    }

    updateOneGroupFlux();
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


void Foam::solvers::SNNeutronics::updateFacePhis()
{
    forAll(facePhis_, directionI)
    {
        facePhis_[directionI] =
            quadrature_.directions()[directionI] & mesh_.Sf();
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
    const volScalarField& delayedSource = delayedNeutroSource();

    neutroResidual = 0.0;

    forAll(flux_, energyI)
    {
        scatteringSource_.prepareGroup(energyI, keff_);
        scalar innerResidual = 0.0;
        label innerIter = 0;

        // Terms that are the same for all directions of the group, built
        // once: time coefficient, total cross section (removal and in-group
        // scattering) and delayed source. The time coefficient keeps the
        // name of the expression it replaces, which forms the ddt scheme
        // key; the other two are the Sp coefficient and a source. They are
        // used through const references: an operator applied to a tmp
        // itself would reuse (overwrite) its field
        const tmp<volScalarField> ttimeCoeff
        (
            (1-eigenvalueNeutronics_)*IV[energyI]
        );
        const tmp<volScalarField> tsigmaTotal
        (
            sigmaRemoval[energyI] + scatteringSource_.selfScattering()
        );
        const tmp<volScalarField> tgroupDelayedSource
        (
            delayedSource * chiDelayed[energyI]
        );
        const volScalarField& timeCoeff = ttimeCoeff();
        const volScalarField& sigmaTotal = tsigmaTotal();
        const volScalarField& groupDelayedSource = tgroupDelayedSource();

        do
        {
            innerResidual = 0.0;
            forAll(angularFlux_[energyI], directionI)
            {
                scatteringSource_.updateIntraSource(directionI);
                facePhi_ = facePhis_[directionI];

                scalar localResidual = solve
                (
                    fvm::ddt
                    (
                        timeCoeff,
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
                        sigmaTotal,
                        angularFlux_[energyI][directionI]
                    )
                ==
                    scatteringSource_.extraSource(directionI)
                  + scatteringSource_.intraSource(directionI)
                  + groupDelayedSource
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


void Foam::solvers::SNNeutronics::printIterationResidual
(
    const label neutroIter,
    const scalar neutroResidual
) const
{
    Info<< "neutroResidual (neutroIter: " << neutroIter << "): "
        << neutroResidual << " after Aitken no: " << aitkenIterNo_
        << endl;
}


void Foam::solvers::SNNeutronics::printFinalResidual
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


void Foam::solvers::SNNeutronics::aitkenAccelerationEigenvalue()
{
    #include "aitkenAccelerationEigenvalue.H"
}


Foam::word Foam::solvers::SNNeutronics::angularFluxName
(
    const label energyI,
    const label directionI
)
{
    // No name may end in "_<digits>": OpenFOAM names the old time of a field
    // <name>_0 and stores no old time for a field so named
    return
        "angularFlux_" + Foam::name(energyI) + "_d" + Foam::name(directionI);
}


void Foam::solvers::SNNeutronics::checkAngularFluxNames() const
{
    // Whether the start time has a field file of this name, as
    // READ_IF_PRESENT would read it
    const auto hasFile = [this](const word& fieldName)
    {
        return
            IOobject
            (
                fieldName,
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ).typeHeaderOk<volScalarField>(true);
    };

    const label nDirections = quadrature_.size();

    // First file with a name of earlier versions, "angularFlux_<g>_<d>"
    word oldName;
    for (label energyI = 0; energyI < xs_.energyGroups(); ++energyI)
    {
        for (label directionI = 0; directionI < nDirections; ++directionI)
        {
            const word name
            (
                "angularFlux_" + Foam::name(energyI)
              + "_" + Foam::name(directionI)
            );

            if (oldName.empty() && hasFile(name))
            {
                oldName = name;
            }
        }
    }

    if (!returnReduceOr(!oldName.empty()))
    {
        return;
    }

    bool newFound = false;
    for (label energyI = 0; energyI < xs_.energyGroups(); ++energyI)
    {
        for (label directionI = 0; directionI < nDirections; ++directionI)
        {
            newFound =
                newFound || hasFile(angularFluxName(energyI, directionI));
        }
    }

    if (!returnReduceOr(newFound))
    {
        FatalErrorInFunction
            << "The start time " << mesh_.time().timeName() << " of region "
            << mesh_.name() << " has angular-flux files with the names of"
            << " earlier versions, angularFlux_<g>_<d>";

        if (!oldName.empty())
        {
            FatalError<< " (" << oldName << ")";
        }

        FatalError
            << ", and none with the names angularFlux_<g>_d<d> of this"
            << " version (angularFlux_0_d0, angularFlux_0_d1, ...). The"
            << " angular fluxes were renamed because OpenFOAM stores no old"
            << " time for a field whose name ends in _0, so direction 0 had"
            << " a wrong time derivative in transients. Rename the files of"
            << " the start time"
            << " (in every processor directory of a decomposed case),"
            << " angularFlux_<g>_<d> to angularFlux_<g>_d<d>"
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::SNNeutronics::SNNeutronics
(
    dynamicFvMesh& mesh
)
:
    spatialNeutronics(mesh, SNFields()),
    quadrature_(mesh, xs_.legendreMoments()),
    facePhi_("facePhi", vector(1, 0, 0) & mesh_.Sf()),
    facePhis_(quadrature_.size()),
    angularFlux_(xs_.energyGroups()),
    scatteringSource_(xs_, quadrature_, flux_, angularFlux_),
    keff0_(0.0),
    keff1_(0.0),
    keff2_(0.0),
    aitkenIterCounter_(0),
    aitkenIterNo_(0)
{
    warnExternalSourceIgnored();
    checkAngularFluxNames();

    // oneGroupFlux_ keeps its read value until the first call: unlike the
    // other spatial solvers, SN does not sum the fluxes here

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
                        angularFluxName(energyI, directionI),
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

    // Omega_d . S_f of every direction, not registered: nothing looks
    // these fields up
    forAll(facePhis_, directionI)
    {
        facePhis_.set
        (
            directionI,
            new surfaceScalarField
            (
                IOobject
                (
                    word::null,
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    IOobject::NO_REGISTER
                ),
                quadrature_.directions()[directionI] & mesh_.Sf()
            )
        );
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::SNNeutronics::correctPhysics()
{
    // Power at the start of the time step, for the time-step control (set
    // by the first call of the step)
    storeStepStartPower();

    residual_ = 0;

    Info<< "Solving neutronics" << endl;

    // Correct XS fields
    xs_.correct();

    // Log line of the former XS set-up, kept until the log text changes
    Info<< "Set XS fields... Done" << endl;

    // Read solver parameters from fvSolution
    const dictionary& neutronTransport =
        mesh_.solutionDict().subDict("neutronTransport");

    aitkenAccelerationEigenvalue_ =
        neutronTransport.getOrDefault("aitkenAccelerationEigenvalue", false);

    neutronIterationResidual_ =
        neutronTransport.getOrDefault<scalar>
        (
            "neutronIterationResidual",
            0.00001
        );

    maxNeutronIterations_ =
        neutronTransport.getOrDefault<label>("maxNeutronIterations", 10);

    innToOutTolerance_ =
        neutronTransport.getOrDefault<scalar>("innToOutTolerance", 0.01);

    maxInnerIter_ = neutronTransport.getOrDefault<label>("maxInnerIter", 3);

    if (aitkenAccelerationEigenvalue_)
    {
        aitkenAccelerationEigenvalue();
    }

    // Update mapped fields
    updateLiquidFuelTransport();

    // Fluxes of the last call, in eigenvalue mode normalised to the target
    // power on the current cross sections and cell volumes, so that
    // updateKeff() takes the ratio of two powers on one operator (at the
    // first call of a run, the initial fluxes)
    updateScalarFluxes();

    if (eigenvalueNeutronics_)
    {
        normalise(power());
    }
    updateScalarFluxes();

    // Precursors with these fluxes: the delayed source of the first outer
    // iteration
    updateFissionSource();
    updatePrecursors();

    label neutroIter = 0;

    scalar neutroResidual = 0.0;

    do
    {
        Info<< nl << "Neutron iteration no:  " << neutroIter << endl;

        solveGroups(neutroResidual);

        // In transient mode the precursors and the delayed source follow
        // the scalar fluxes of each outer iteration (those of the last
        // inner sweep of each group), so that the converged iterate
        // satisfies the precursor equations with the fission source of the
        // end of the time step. Eigenvalue mode does one outer iteration
        // per call and keeps the precursors of the start of the call
        if (!eigenvalueNeutronics_)
        {
            updateFissionSource();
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

    updateScalarFluxes();

    const scalar pTot = updatePowerDensities();

    // The log line gives the power before the normalisation
    printFinalResidual(neutroIter, neutroResidual, pTot);

    warnIterationLimit(neutroIter, neutroResidual);

    if (eigenvalueNeutronics_)
    {
        updateKeff(pTot);

        // Fluxes and power densities normalised to the target power, which
        // is then the power of the written fields and of reactorState
        normalise(pTot);
        normalisePowerDensities(pTot);

        writePower(pTarget_);
    }
    else
    {
        // Output the integrated power in reactor state
        writePower(pTot);
    }

    residual_ = max(residual_, neutroResidual);
}


void Foam::solvers::SNNeutronics::deformMesh()
{
    spatialNeutronics::deformMesh();

    // The face fluxes built by the constructor belong to the mesh read at
    // the start of the run; after a move the streaming term needs the faces
    // of the moved mesh, consistent with its cell volumes
    if (mesh_.moving())
    {
        updateFacePhis();
    }
}


// ************************************************************************* //
