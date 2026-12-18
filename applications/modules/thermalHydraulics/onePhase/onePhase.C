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

#include "onePhase.H"
#include "addToRunTimeSelectionTable.H"
#include "regimeMapModel.H"
#include "IOFieldField.H"
#include "processorFvPatch.H"
#include "cyclicFvPatch.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

//- True if the restart fields are written (controlDict writeRestartFields)
bool writeRestartFields(const Foam::Time& runTime)
{
    return runTime.controlDict().getOrDefault<bool>
    (
        "writeRestartFields",
        true
    );
}

//- Precision to which the energy stored in the start time must match, cell
//  by cell, the energy that the thermo derives from the temperature read, to
//  be taken as the restart state: one unit in the 6th significant digit (the
//  default writePrecision) of the energy and, through the heat capacity, of
//  the temperature. When both come from the run being continued, they differ
//  by the rounding of the written fields (at most half that unit with 6
//  digits; nothing in binary or with 17 digits) and by the convergence of the
//  thermo's temperature solve (round-off, or about 1e-9 of the energy for a
//  heat capacity varying like that of sodium). A heat capacity changed by
//  1 %, or a temperature changed by more than about 0.01 K, exceeds it
const Foam::scalar restartEnergyPrecision = 1e-5;

//- Create the old-time copy of every registered field of type FieldType of
//  the registry that is written (AUTO_WRITE, the state read back on a
//  restart), from its present value (old-time fields excluded)
template<class FieldType>
void createOldTimes(const Foam::objectRegistry& obr)
{
    for (const FieldType& field : obr.csorted<FieldType>())
    {
        if
        (
            field.writeOpt() == Foam::IOobject::AUTO_WRITE
         && !field.name().ends_with("_0")
        )
        {
            field.oldTime();
        }
    }
}

} // End anonymous namespace

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(onePhase, 0);
    addToRunTimeSelectionTable
    (
        solver,
        onePhase,
        dynamicFvMesh
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::onePhase::onePhase
(
    dynamicFvMesh& mesh
)
:
    thermalHydraulicsModel
    (
        mesh.time(),
        mesh,
        fv::options::New(mesh)
    ),
    // The structure needs to be created before the fluids because
    // the turbulence models created by the fluids might require a reference
    // to the structure (obtained via objectRegistry lookup in the specific
    // turbulence model class)
    structure_
    (
        this->subDict("structureProperties"),
        mesh,
        this->powerDensityNeutronics_
    ),
    fluid_
    (
        (this->found("fluidProperties"))
            ? this->subDict("fluidProperties")
            : *this,
        mesh,
        word(""),   // This is the phase name, setting it to "" signals a
                    // onePhase solver to the rest of the FFS library
        this->powerDensityNeutronicsToLiquid_,
        false       // No need to read or write the fluid phaseFraction in
                    // onePhase, it is tied to the structure phaseFraction
    ),
    FSPair_(fluid_, structure_, *this),
    residual_(0),
    energyResidual_(0),
    restart_(false),
    cumulContErrIO_
    (
        IOobject
        (
            "cumulativeContErr",
            mesh.time().timeName(),
            "uniform",
            mesh,
            IOobject::READ_IF_PRESENT,
            writeRestartFields(mesh.time())
          ? IOobject::AUTO_WRITE
          : IOobject::NO_WRITE
        ),
        dimensionedScalar(word::null, dimMass, Zero)
    ),
    initialFluidMassIO_
    (
        IOobject
        (
            "initialFluidMass",
            mesh.time().timeName(),
            "uniform",
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        dimensionedScalar(word::null, dimMass, Zero)
    )
{

    // Create turbulence model
    fluid_.constructTurbulenceModel();

    // Set phase fraction fields (constant in time), structure has priority
    fluid_.volScalarField::operator=(1.0-structure_);

    // The normalized field is non-trivial (i.e. different than 1) only in the
    // twoPhase solver. However, it is used by some models in the shared
    // thermal-hydraulics library, so it should be set nonetheless! The most
    // important quantity that relies on this is the Reynolds computed by
    // the fluidStructurePair object
    fluid_.normalized() = fluid_/(1.0-structure_);

    // Set fluid characteristic dimension to structure hydraulic diameter.
    // This is handled by the fluidGeometry class in the twoPhase solver
    // (as the fluid characteristic dimension will depend on the regime)
    // so here I need to do it manually. Since I assume that the structure is
    // immutable, this is done only once
    fluid_.Dh() = structure_.Dh();

    // Initialize fluid-intensive fluxes (i.e. that depend on the phase
    // fraction, namely alphaPhi and alphaRhoPhi, which are the REAL
    // volumetric flux in m3/s and the REAL mass flux in kg/s. By REAL I mean
    // not superficial). This is done after the phaseFraction normalization
    // step to ensure consistency. This step has an effect ONLY IF the
    // alphaPhi, alphaRhoPhi fields were NOT found on disk
    fluid_.initAlphaPhis();

    // Restart state written by a previous onePhase run (writeRestartFields)
    readRestartState();

    // Initialize continuity errors. It's important to do it here or, if not
    // solving for fluidMechanics, these would never get corrected. On a
    // restart of a run that solves the flow, the continuity error read from
    // the start time is kept: it includes the time derivative of the
    // density, which cannot be recomputed here
    if
    (
        !restart_
     || !mesh_.solutionDict().subDict("PIMPLE").get<bool>("solveFluidMechanics")
     || !IOobject
        (
            fluid_.contErr().name(),
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ
        ).typeHeaderOk<volScalarField>(true)
    )
    {
        correctContErr();
    }

    // The total volumetric flux is the REAL fluid volumetric flux. Might
    // as well remove phi_ entirely as a field, I know... Maybe in the future
    phi_ = fluid_.alphaPhi();

    // The cumulative continuity error continues on a restart, else starts
    // from zero
    if (!restart_)
    {
        cumulContErrIO_.value() = 0;
    }
    fluid_.cumulContErr() = cumulContErrIO_.value();

    // Fluid mass to which the pressure of closed compressible volumes is
    // corrected (updatePP_rghRho_1p.H): on a restart the one of the
    // interrupted run, written only where the correction applies
    if
    (
        restart_
     && IOobject
        (
            initialFluidMassIO_.name(),
            mesh_.time().timeName(),
            "uniform",
            mesh_,
            IOobject::NO_READ
        ).typeHeaderOk<uniformDimensionedScalarField>(true)
    )
    {
        initialFluidMass_.value() = initialFluidMassIO_.value();
    }
    else
    {
        initialFluidMass_ = fvc::domainIntegrate(fluid_.rho()*fluid_);
        initialFluidMassIO_.value() = initialFluidMass_.value();
    }
    if
    (
        writeRestartFields(mesh_.time())
     && p_rgh_.needReference()
     && !fluid_.Boussinesq()
     && fvc::domainIntegrate(fluid_.thermo().psi()).value()/gSum(mesh_.V())
     >= 1e-8
    )
    {
        initialFluidMassIO_.writeOpt(IOobject::AUTO_WRITE);
    }

    // Pipe junctions (discontinuousCyclicAMI): the junction flux of the
    // pressure equation (junctionFluxes_1p.H) pairs the faces of the two
    // patches one to one, and the flux factor of correctFluxAndAreas is not
    // applied in the faceCentered mode
    forAll(mesh_.boundary(), patchi)
    {
        if (!isA<discontinuousCyclicAMIFvPatch>(mesh_.boundary()[patchi]))
        {
            continue;
        }

        const discontinuousCyclicAMIFvPatch& jp =
            refCast<const discontinuousCyclicAMIFvPatch>
            (
                mesh_.boundary()[patchi]
            );

        if (jp.owner())
        {
            const AMIPatchToPatchInterpolation& ami = jp.AMI();

            bool oneToOne = true;
            for (const labelList& addr : ami.srcAddress())
            {
                oneToOne = oneToOne && (addr.size() == 1);
            }
            for (const labelList& addr : ami.tgtAddress())
            {
                oneToOne = oneToOne && (addr.size() == 1);
            }

            if (!returnReduceAnd(oneToOne))
            {
                FatalErrorInFunction
                    << "Junction patches " << jp.name() << " and "
                    << jp.neighbPatch().name() << ": their faces do not"
                    << " match one to one (each face must overlap one face"
                    << " of the other patch). The fluxes of the two sides are"
                    << " paired face by face and would not be conserved"
                    << exit(FatalError);
            }
        }

        const volVectorField& U = fluid_.U();
        if
        (
            momentumMode_ == momentumMode::faceCentered
         && isA<conditionalCyclicAMIFvPatchVectorField>(U.boundaryField()[patchi])
         && refCast<const conditionalCyclicAMIFvPatchVectorField>
            (
                U.boundaryField()[patchi]
            ).correctFluxAndAreas()
        )
        {
            FatalErrorInFunction
                << "Patch " << jp.name() << " (correctFluxAndAreas): the"
                << " flux factor of a T-junction is not applied in the"
                << " momentum mode faceCentered, and the flow would not be"
                << " conserved at the junction; use cellCentered or"
                << " cellCenteredFaceReconstruction" << exit(FatalError);
        }
    }

    Info << endl;
}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void Foam::solvers::onePhase::readRestartState()
{
    // The energy is the solved variable and the temperature is derived from
    // it, but the thermo derives the energy from the temperature read from
    // disk. With writeRestartFields the energy field is also written, and
    // read back here: a restart then continues from the energy of the
    // interrupted run. The temperature and the properties are unchanged: from
    // the energy it derives from T, the thermo recovers exactly T
    volScalarField& he = fluid_.thermo().he();

    if (writeRestartFields(mesh_.time()))
    {
        he.writeOpt(IOobject::AUTO_WRITE);
        fluid_.contErr().writeOpt(IOobject::AUTO_WRITE);
    }

    if
    (
        IOobject
        (
            he.name(),
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ
        ).typeHeaderOk<volScalarField>(true)
    )
    {
        const volScalarField heStored
        (
            IOobject
            (
                he.name(),
                mesh_.time().timeName(),
                mesh_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ),
            mesh_
        );

        // The stored energy is used only if it is the energy of the
        // temperature read, as at a restart of the run that wrote both. A
        // temperature changed since (setFields, mapFields, an edited T) or a
        // changed thermophysical model gives another energy: the run then
        // starts as from a time without the energy field, with the energy
        // derived from the temperature and without the stored fluid flux
        const scalarField& heT(he.primitiveField());
        const scalarField& heS(heStored.primitiveField());
        const scalarField& T(fluid_.thermo().T().primitiveField());
        const tmp<volScalarField> tCp(fluid_.thermo().Cp());
        const scalarField& Cp(tCp().primitiveField());

        // Largest difference, in units of the precision above
        scalar mismatch(0);
        forAll(heT, celli)
        {
            mismatch = max
            (
                mismatch,
                mag(heS[celli] - heT[celli])
               /(
                    restartEnergyPrecision
                   *(mag(heT[celli]) + Cp[celli]*mag(T[celli]))
                  + VSMALL
                )
            );
        }
        reduce(mismatch, maxOp<scalar>());

        if (debug)
        {
            Info<< "onePhase: stored " << he.name() << " against the "
                << he.name() << " of the temperature read: largest difference "
                << mismatch << " units of the 6th significant digit" << endl;
        }

        if (mismatch <= 1)
        {
            Info<< "Reading " << he.name() << " (restart)" << endl;

            he == heStored;

            restart_ = true;
        }
        else
        {
            WarningInFunction
                << "The " << he.name() << " stored in the start time differs "
                << "from the " << he.name() << " of the temperature read by up "
                << "to " << mismatch << " units of their 6th significant "
                << "digit: the temperature or the thermophysical model has "
                << "changed since it was written (or the fields were written "
                << "with fewer than 6 digits). The run starts as from a time "
                << "without the energy field: " << he.name() << " is derived "
                << "from the temperature, and the stored fluid flux "
                << fluid_.phi().name() << " is not used." << endl;

            // The fluid flux was read with the energy, from the same state
            fluid_.discardRestartPhi();
        }
    }

    // On a restart, create the old-time copies of the written fields of the
    // region now, from the values read. A field gets an old-time copy at its
    // first oldTime(), which in the first time step of a run can come after
    // the field was updated (p before the dpdt term of the energy equation,
    // the passive-structure and fuel-pin temperatures between PIMPLE
    // iterations), so the copy holds the updated value. In an uninterrupted
    // run the copies exist from the first time step on and are stored at the
    // start of each step: creating them here makes a restart do the same
    if (restart_)
    {
        createOldTimes<volScalarField>(mesh_);
        createOldTimes<volVectorField>(mesh_);
        createOldTimes<volSymmTensorField>(mesh_);
        createOldTimes<volTensorField>(mesh_);
        createOldTimes<surfaceScalarField>(mesh_);
        createOldTimes<IOFieldField<Field, scalar>>(mesh_);
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

// Solve according to flags
void Foam::solvers::onePhase::correctPhysics()
{
    residual_ = 0;
    energyResidual_ = 0;

    bool solveEnergy(mesh_.solutionDict().subDict("PIMPLE").get<bool>("solveEnergy"));
    bool solveFluidMechanics(mesh_.solutionDict().subDict("PIMPLE").get<bool>("solveFluidMechanics"));

    Info<< "Region :" << mesh_.name() << nl << endl;


    while (pimple_.loop())
    {

        if (solveFluidMechanics or solveEnergy)
            correctModels(true, true);

        if (solveFluidMechanics)
            correctFluidMechanics();

        if (solveEnergy)
            correctEnergy();

        Info<< endl;
    }
}

void Foam::solvers::onePhase::correctTightlyCoupledPhysics()
{
    energyResidual_ = 0;
    Info<< nl;
    bool solveEnergy(mesh_.solutionDict().subDict("PIMPLE").get<bool>("solveEnergy"));
    correctModels(true,true);

    if (solveEnergy)
        correctEnergy();

    Info<< nl;
}

void Foam::solvers::onePhase::correctFluidMechanics()
{
    #include "UEqn_1p.H"
    if (momentumMode_ == momentumMode::faceCentered)
    {
        #include "pEqnf_1p.H"
    }
    else
    {
        #include "pEqn_1p.H"
    }

    // Continuity error adjustment and infos
    correctContErr();
    printContErr();
    calcCumulContErr();
}

void Foam::solvers::onePhase::correctEnergy()
{
    #include "EEqn_1p.H"
}

void Foam::solvers::onePhase::correctModels
(
    bool solveFluidDynamics,
    bool solveEnergy
)
{
    this->correctRegimeMaps();
    FSPair_.correct(solveFluidDynamics, solveEnergy);
}

void Foam::solvers::onePhase::correctCourant()
{
    CoNum_ = 0.0;
    meanCoNum_ = 0.0;

    scalarField sumPhi
    (
        fvc::surfaceSum(mag(phi_))().primitiveField()/fluid_.primitiveField()
    );

    CoNum_ = 0.5*gMax(sumPhi/mesh_.V().field())*runTime_.deltaTValue();

    meanCoNum_ =
        0.5*(gSum(sumPhi)/gSum(mesh_.V().field()))*runTime_.deltaTValue();

    Info<< "Courant Number (avg max) = " << meanCoNum_
        << " " << CoNum_ << endl;
}

void Foam::solvers::onePhase::correctContErr()
{
    volScalarField& cE(fluid_.contErr());
    volScalarField& rho(fluid_.rho());

    cE =
    (
        fvc::ddt(fluid_, rho)
    +   fvc::div(fluid_.alphaRhoPhi())
    -   (fvOptions_(fluid_, rho) & rho)
    );

    cE.correctBoundaryConditions();
}


void Foam::solvers::onePhase::printContErr()
{
    volScalarField contErrRel(fluid_.contErr()/fluid_.rho());

    Info<< "Instantaneous relative continuity error (avg) = "
        << contErrRel.weightedAverage(mesh_.V()).value()
        << " 1/s" << endl;
}

void Foam::solvers::onePhase::calcCumulContErr()
{
    if (pimple_.finalIter())
    {
        scalar& cumulContErr(fluid_.cumulContErr());
        const volScalarField& cE(fluid_.contErr());

        const scalarField& V(mesh_.V());
        const scalar& dt(mesh_.time().deltaTValue());

        scalar totV(0);
        scalar deltaCumulContErr(0);

        forAll(V, i)
        {
            const scalar& Vi(V[i]);
            deltaCumulContErr += cE[i]*Vi*dt;
            totV += Vi;
        }
        reduce(deltaCumulContErr, sumOp<scalar>());
        reduce(totV, sumOp<scalar>());

        cumulContErr += deltaCumulContErr;
        cumulContErrIO_.value() = cumulContErr;

        Info<< "Cumulative continuity error = "
            << (cumulContErr/totV)
            << " kg/m3" << endl;
    }
}


scalar Foam::solvers::onePhase::maxDeltaT()
{
    this->correctCourant();
    scalar newDeltaT = runTime_.controlDict().getOrDefault<scalar>("maxDeltaT", GREAT);
    scalar maxCo = runTime_.controlDict().getOrDefault<scalar>("maxCo", 1.0);
    scalar maxDeltaTFact = maxCo/(CoNum_ + SMALL);
    scalar deltaTFact = min(min(maxDeltaTFact, 1.0 + 0.1*maxDeltaTFact), 1.2);
    return min(deltaTFact*runTime_.deltaTValue(),newDeltaT);
}


// ************************************************************************* //