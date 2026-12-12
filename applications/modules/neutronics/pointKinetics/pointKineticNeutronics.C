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

#include "pointKineticNeutronics.H"
#include "zeroGradientFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(pointKineticNeutronics, 0);

    addToRunTimeSelectionTable
    (
        solver,
        pointKineticNeutronics,
        dynamicFvMesh
    );
}
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::solvers::pointKineticNeutronics::initialFissionPower
(
    const dictionary& reactorState,
    const bool restart,
    const scalar power,
    timeProfile& decayPowerTimeProfile,
    const Time& runTime,
    scalar& decayPower
)
{
    scalar fissionPower
    (
        restart ? reactorState.get<scalar>("fissionPower") : power
    );

    //  Check if decay power provided. On a restart the fission power was read
    //  from reactorState, not recomputed as power - decay power
    if (decayPowerTimeProfile.valid())
    {
        decayPower = decayPowerTimeProfile.value(runTime.timeOutputValue());
        if (!restart)
        {
            fissionPower = power - decayPower;
        }
    }

    return fissionPower;
}


Foam::word Foam::solvers::pointKineticNeutronics::readFluidRegionName
(
    const dictionary& nuclearData,
    const dictionary& neutronicsProperties
)
{
    const word inNuclearData
    (
        nuclearData.getOrDefault<word>("fluidRegionName", word::null)
    );
    const word inProperties
    (
        neutronicsProperties.getOrDefault<word>("fluidRegionName", word::null)
    );

    if
    (
        !inNuclearData.empty()
     && !inProperties.empty()
     && inNuclearData != inProperties
    )
    {
        WarningInFunction
            << "fluidRegionName is " << inNuclearData << " in nuclearData and "
            << inProperties << " in neutronicsProperties: point kinetics uses "
            << inNuclearData << " of nuclearData (liquid-fuel precursor flux"
            << " and GEM term of the flat keywords). Delete one of the two"
            << " entries" << endl;
    }

    if (!inNuclearData.empty())
    {
        return inNuclearData;
    }
    if (!inProperties.empty())
    {
        return inProperties;
    }
    return word("fluidRegion");
}


void Foam::solvers::pointKineticNeutronics::solveSolidFuel()
{
    // Powers [W] that the fields represent: those of the previous solve,
    // of this time step or of the previous one. The fields are rescaled
    // from them, so that the solves of a time step repeated by a coupling
    // loop do not compound the rescaling
    const scalar fieldPower(power_);
    const scalar fieldFissionPower(prke_.fissionPower());
    const scalarList fieldPrecursorPowers(prke_.precursorPowers());

    // True in the first time step of the run, whose first solve
    // establishes the feedback references
    bool initialize = false;
    if (mesh_.time().timeIndex() == mesh_.time().startTimeIndex()+1)
    {
        initialize = true;
    }

    // Averages of the feedback fields
    feedback_.correct();

    // The references are established at the first solve of the run only:
    // the next Picard sweeps of the first time step would otherwise read
    // them back from reactorState, rounded to writePrecision by
    // dictionary::set
    if (initialize && !feedback_.referencesSet())
    {
        feedback_.setReferences(reactorState_);
    }

    // Reactivity terms and total reactivity
    totalReactivity_ = feedback_.reactivity(precEquilibriumReactivity_);

    // Get current simulation time
    const scalar timeOutput(mesh_.time().timeOutputValue());

    // Update external source power, with the modulation of the time step
    // (powerMonitoring: once per time step, at its first solve)
    source_.correct
    (
        timeOutput,
        timeIndex_ != mesh_.time().timeIndex(),
        power_,
        mesh_.time().deltaT().value(),
        externalSourceModulationTimeProfile_
    );

    // Update decayPower_, if available
    if (decayPowerTimeProfile_.valid())
    {
        decayPower_ = decayPowerTimeProfile_.value(timeOutput);
    }

    // Update old time step values if time step has changed
    if (timeIndex_ != mesh_.time().timeIndex())
    {
        timeIndex_ = mesh_.time().timeIndex();
        prke_.storeOldValues();
        source_.storeOldValues();
    }

    // One implicit Euler step of the fission power, the precursor powers
    // and the external source power
    prke_.advance
    (
        mesh_.time().deltaT().value(),
        totalReactivity_,
        source_.subcriticalIndex(),
        source_.powerOld()
    );

    // Update total power
    power_ = prke_.fissionPower() + decayPower_;

    // Rescale the fluxes by the ratio of the new fission power to the one
    // they represent, the power densities by that of the total power and
    // the precursors, if they were initially present, by that of their
    // precursor power
    const scalar powerDensityScaleFactor = power_/fieldPower;
    scaler_.scale
    (
        prke_.fissionPower()/fieldFissionPower,
        powerDensityScaleFactor
    );
    scaler_.scalePrecursors
    (
        prke_.precursorPowers(),
        fieldPrecursorPowers
    );

    // Keep the restart state in reactorState current. reactorState is
    // AUTO_WRITE: whenever it is written with the fields (at the end of a
    // written time step, or by a writeNow), it holds the values of the last
    // solve
    setRestartState();

    // Power fields of other regions, by the same ratio of the total power
    scaler_.scaleOtherRegions(mesh_.time(), powerDensityScaleFactor);

    Info<< endl << "pointKinetics: " << endl;
    printInfo();
}


void Foam::solvers::pointKineticNeutronics::solveLiquidFuel()
{
    // Powers [W] that the fields represent, as in solveSolidFuel()
    const scalar fieldPower(power_);
    const scalar fieldFissionPower(prke_.fissionPower());

    // Get solution control
    const dictionary& neutronTransport =
        mesh_.solutionDict().subDict("neutronTransport");

    scalar neutronIterationResidual =
        neutronTransport.getOrDefault<scalar>
        (
            "neutronIterationResidual",
            0.00001
        );
    int maxNeutronIterations =
        neutronTransport.getOrDefault<int>("maxNeutronIterations", 10);

    // Averages of the feedback fields
    feedback_.correct();

    // Update external source power, with the modulation of the time step
    // (powerMonitoring: once per time step, at its first solve), as for
    // solid fuel
    source_.correct
    (
        mesh_.time().timeOutputValue(),
        timeIndex_ != mesh_.time().timeIndex(),
        power_,
        mesh_.time().deltaT().value(),
        externalSourceModulationTimeProfile_
    );

    // Update old time step values if time step has changed
    if (timeIndex_ != mesh_.time().timeIndex())
    {
        timeIndex_ = mesh_.time().timeIndex();
        prke_.storeOldValues();
        source_.storeOldValues();
    }

    scalar dt(mesh_.time().deltaT().value());

    // Reference feedback state (reference temperatures/densities and the
    // precursor-equilibrium reactivity) is established/loaded at the first
    // step of every run, independently of initPrecursorsLiquidFuel. This
    // mirrors the solid-fuel path (solveSolidFuel) and, together with the
    // reads below, allows a restart to recover these cheap scalars from
    // reactorState without repeating the expensive equilibrium precursor
    // solve.
    bool initReferenceState =
        (mesh_.time().timeIndex() == mesh_.time().startTimeIndex()+1);

    // Whether to compute the equilibrium precursor distribution via the
    // pseudo time-stepping solve below. This is the expensive step (the
    // ~hours process) and is only performed on explicit request, at the
    // first solve of the run: the next Picard sweeps of the first time step
    // would repeat it with the fission power of the previous sweep in the
    // source, while beta with recirculation is divided by the fission power
    // at the start of the step, which biases precEquilibriumReactivity
    const bool initialize =
        liquid_->initPrecursors() && initReferenceState
     && !liquid_->initialised();

    // The references are established at the first solve of the run only:
    // the next Picard sweeps of the first time step would otherwise read
    // them back from reactorState, rounded to writePrecision by
    // dictionary::set
    if (initReferenceState && !feedback_.referencesSet())
    {
        feedback_.setReferences(reactorState_);

        // Load the precursor-equilibrium reactivity persisted by a previous
        // initialization run. When it is present (a restart from a run that
        // computed it) it is read back here, so the transient can start from
        // the correct steady state without redoing the equilibrium precursor
        // solve. When it is absent and we are not about to compute it now,
        // the transient would start from a non-critical state: warn the
        // user.
        if (reactorState_.found("precEquilibriumReactivity"))
        {
            precEquilibriumReactivity_ =
                reactorState_.get<scalar>("precEquilibriumReactivity");
        }
        else if (!initialize)
        {
            WarningInFunction
                << "precEquilibriumReactivity not found in reactorState "
                << "while initPrecursorsLiquidFuel is false. The precursor "
                << "equilibrium state has never been computed, so this "
                << "liquid-fuel transient will start from a non-equilibrium "
                << "(non-critical) condition. Run once with "
                << "initPrecursorsLiquidFuel = true to generate it, then "
                << "restart with the flag off to reuse it." << endl;
        }
    }

    // Reactivity terms and total reactivity
    totalReactivity_ = feedback_.reactivity(precEquilibriumReactivity_);

    // Get current simulation time
    const scalar timeOutput(mesh_.time().timeOutputValue());

    // Update decayPower_, if available
    if (decayPowerTimeProfile_.valid())
    {
        decayPower_ = decayPowerTimeProfile_.value(timeOutput);
    }

    // Correct the diffusion coefficient and flux
    liquid_->updateTransport(liquidFuelFields(), rhoCool_);

    // Calc equilibrium precPK at the steady-state using pseudo time stepping
    // or a steady solve
    if (initialize)
    {
        liquid_->initialise(liquidFuelFields(), prke_);
    }

    // Calc beta for liquid fuel
    liquid_->correctBeta(liquidFuelFields().alpha(), prke_);

    // Calc the precEquilibriumReactivity
    if (initialize)
    {
        precEquilibriumReactivity_ = 0.0;
        precEquilibriumReactivity_ += prke_.beta();
        precEquilibriumReactivity_ -= liquid_->beta();

        // Persist it in reactorState (AUTO_WRITE) so a later restart can
        // reload it (see the reference-state block above) instead of
        // recomputing the equilibrium precursor distribution.
        reactorState_.set
        (
            "precEquilibriumReactivity",
            precEquilibriumReactivity_
        );

        // totalReactivity_ with the new precEquilibriumReactivity_; the
        // terms are evaluated again with the same averages and time, so the
        // log shows the values of the first evaluation
        totalReactivity_ = feedback_.reactivity(precEquilibriumReactivity_);
    }

    Info<< "Beta[pcm] =  " << prke_.beta()*1e+5 << nl << endl;
    Info<< "liquidFuelBeta[pcm] =  " << liquid_->beta()*1e+5 << nl << endl;
    Info<< "precEquilibriumReactivity[pcm] =  "
        << precEquilibriumReactivity_*1e+5 << nl << endl;

    // Iterate precursors and power till sufficiently small prec residual;
    // the external source enters as in solveSolidFuel(), with the source
    // power of the time step (set at its first solve; in transient mode
    // from the modulation at the end of the step). The largest initial
    // residual of the precursor equations is the residual of this solver
    // in the coupling loops (getResidual())
    residual_ = liquid_->solveTransient
    (
        liquidFuelFields(),
        prke_,
        dt,
        totalReactivity_,
        source_.subcriticalIndex(),
        source_.powerOld(),
        neutronIterationResidual,
        maxNeutronIterations
    );
    power_ = prke_.fissionPower() + decayPower_;

    // Rescale the fluxes by the ratio of the new fission power to the one
    // they represent, the power densities and the power fields of other
    // regions by that of the total power
    const scalar powerDensityScaleFactor = power_/fieldPower;
    scaler_.scale
    (
        prke_.fissionPower()/fieldFissionPower,
        powerDensityScaleFactor
    );
    scaler_.scaleOtherRegions(mesh_.time(), powerDensityScaleFactor);

    // Keep the restart state in reactorState current. reactorState is
    // AUTO_WRITE: whenever it is written with the fields (at the end of a
    // written time step, or by a writeNow), it holds the values of the last
    // solve
    setRestartState();

    Info<< endl << "pointKinetics: " << endl;
    printInfo();
}


void Foam::solvers::pointKineticNeutronics::printInfo() const
{
    Info<< "    totalPower = " << power_ << " W" << nl
        << "    -> fission = " << prke_.fissionPower() << " W" << nl
        << "    -> decay   = " << decayPower_ << " W" << nl
        << "    totalReactivity   = " << (totalReactivity_*1e5) << " pcm"
        << nl;

    feedback_.printReactivities();

    source_.printInfo();

    if (liquidFuel_)
    {
        Info<< "    Initial reactivity loss due to delayed neutron precursors "
            << "movement = " << (precEquilibriumReactivity_*1e5) << " pcm"
            << nl
            << "    Estimated Beta including DNP recirculation = "
            << (liquid_->beta()*1e5) << " pcm"
            << endl;
    }

    feedback_.printStates();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::pointKineticNeutronics::pointKineticNeutronics
(
    dynamicFvMesh& mesh
)
:
    neutronics(mesh, true),
    nuclearData_
    (
        IOobject
        (
            "nuclearData",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    fluidRegionName_(readFluidRegionName(nuclearData_, *this)),
    restart_(reactorState_.found("fissionPower", keyType::LITERAL)),
    power_(reactorState_.get<scalar>("power")),
    decayPower_(0.0),
    decayPowerTimeProfile_
    (
        reactorState_,
        "decayPowerTimeProfile",
        mesh.time()
    ),
    initialFissionPower_
    (
        initialFissionPower
        (
            reactorState_,
            restart_,
            power_,
            decayPowerTimeProfile_,
            mesh.time(),
            decayPower_
        )
    ),
    source_
    (
        externalSource_,
        reactorState_,
        nuclearData_,
        externalSourceNeutronics_,
        restart_,
        power_,
        initialFissionPower_
    ),
    precEquilibriumReactivity_(0.0),
    totalReactivity_(0.0),
    prke_(nuclearData_, reactorState_, initialFissionPower_),
    timeIndex_(mesh.time().timeIndex()),
    defaultPrec_
    (
        IOobject
        (
            "defaultPrec",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless/dimVol, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    feedback_
    (
        mesh,
        oneGroupFlux_,
        nuclearData_,
        *this,
        fluidRegionName_,
        reactorState_,
        restart_
    ),
    energyGroups_(0),
    fluxes_(0),
    prec_(0),
    scaler_
    (
        fluxes_,
        oneGroupFlux_,
        powerDensity_,
        secondaryPowerDensity_,
        prec_,
        nuclearData_
    ),
    liquid_()
{
    //  The zones of fuelZones must exist, also with solid fuel, which does
    //  not use them: a wrong name stops the run here, as before
    for
    (
        const word& zoneName
      : nuclearData_.getOrDefault<wordList>("fuelZones", wordList())
    )
    {
        (void)mesh_.cellZones()[zoneName];
    }

    //  Cannot work in eigenvalue mode for obvious reasons, it makes no sense
    if (eigenvalueNeutronics_)
    {
        FatalErrorInFunction
            << "pointKinetics model incompatible with eigenvalueNeutronics"
            << exit(FatalError);
    }

    //  A keyword of the FMU tutorials that no code reads
    warnUnreadKeyword
    (
        nuclearData_,
        "externalReactivityNameFromFMU",
        "a value from an FMU reaches the external reactivity through"
        " externalReactivityTimeProfile { type fmi; nameFromFMU <name>; }"
    );

    if (liquidFuel_)
    {
        createLiquidFuelTransport
        (
            neutronicsModels::liquidFuelTransport::options
            {
                IOobject::AUTO_WRITE,         // alphaWrite
                IOobject::READ_IF_PRESENT,    // alphatRead
                IOobject::AUTO_WRITE,         // alphatWrite
                nuclearData_.getOrDefault<dimensionedScalar>
                (
                    "mu",
                    dimensionedScalar("", dimMass/dimLength/dimTime, 0.0)
                )
            }
        );

        //  Prints the liquid-fuel options
        liquid_.reset
        (
            new neutronicsModels::liquidFuelPointKinetics
            (
                mesh_,
                nuclearData_,
                *this,
                fluidRegionName_,
                oneGroupFlux_,
                defaultPrec_,
                prke_.nDelayedGroups()
            )
        );
    }

    //  Check that provided power is > 0
    if (power_ <= 0)
    {
        FatalErrorInFunction
            << "Set power > 0 !"
            << exit(FatalError);
    }

    //  The fluxes are rescaled by the change of the fission power, which
    //  must therefore be > 0
    if (initialFissionPower_ <= 0)
    {
        if (restart_)
        {
            FatalIOErrorInFunction(reactorState_)
                << "fissionPower of reactorState is " << initialFissionPower_
                << " W: point kinetics needs a positive fission power, since"
                << " it rescales the fluxes by its change"
                << exit(FatalIOError);
        }

        FatalIOErrorInFunction(reactorState_)
            << "The fission power at the start, power " << power_
            << " W of reactorState minus the decay power " << decayPower_
            << " W of decayPowerTimeProfile at time "
            << mesh.time().timeName() << ", is " << initialFissionPower_
            << " W: point kinetics needs a positive fission power, since it"
            << " rescales the fluxes by its change. power and"
            << " decayPowerTimeProfile must refer to the same domain (the"
            << " whole core, or the sector of the mesh)"
            << exit(FatalIOError);
    }

    //  Create fluxes_ PtrList. If pre-existing flux fields exist in the start
    //  time folder, read those and determine the number of energy groups. If
    //  they do not exist, read the number of energy groups from nuclearData
    //  and create the corresponding number of flux fields, scaled so to add
    //  up to oneGroupFlux (if it does not exist, defaults to 1/m2/s). If
    //  the energyGroups keyword is not found, deafults to only one energy
    //  group. Again, most of this has nothing to do with the pointKinetics
    //  model iteself (there is no energy dependence), but it is used to
    //  scale all the fluxes according to pointKinetic results.
    //  On a restart, the oneGroupFlux read from the restart time is the state
    //  of the interrupted run: it is neither reset by initialOneGroupFluxByZone
    //  nor rebuilt as the sum of the group fluxes (rescaled one by one, their
    //  sum differs from it by round-off)
    IOobject oneGroupFluxHeader
    (
        "oneGroupFlux",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );
    const bool restartFlux
    (
        restart_ && oneGroupFluxHeader.typeHeaderOk<volScalarField>(true)
    );

    while (true)
    {
        word fluxName = "flux"+Foam::name(energyGroups_);

        IOobject fluxHeader
        (
            fluxName,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ
        );

        if (fluxHeader.typeHeaderOk<volScalarField>(true))
        {
            fluxes_.append
            (
                new volScalarField
                (
                    IOobject
                    (
                        fluxName,
                        mesh.time().timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh
                )
            );
            energyGroups_++;
        }
        else
        {
            break;
        }
    }
    if (fluxes_.size() == 0)
    {
        //  One group flux is init from this dict ONLY IF no existing flux
        //  files are already present (otherwise it is just reconstructed
        //  from the sum of those)
        if (nuclearData_.found("initialOneGroupFluxByZone") && !restartFlux)
        {
            const dictionary& initialOneGroupFluxes
            (
                nuclearData_.subDict("initialOneGroupFluxByZone")
            );
            oneGroupFlux_ *= 0.0;
            forAllConstIter
            (
                dictionary,
                initialOneGroupFluxes,
                iter
            )
            {
                DynamicList<label> cells(0);
                word zoneName(iter->keyword());
                scalar initialOneGroupFlux
                (
                    initialOneGroupFluxes.get<scalar>(zoneName)
                );
                forAllConstIter
                (
                    DynamicList<label>,
                    mesh.cellZones()[zoneName],
                    cIter
                )
                {
                    cells.append(*cIter);
                }
                forAll(cells, i)
                {
                    oneGroupFlux_[cells[i]] = initialOneGroupFlux;
                }
            }
            oneGroupFlux_.correctBoundaryConditions();
            if (liquidFuel_)
            {
                liquid_->setInitOneGroupFlux(oneGroupFlux_);
            }
        }

        energyGroups_ =
            nuclearData_.getOrDefault<scalar>("energyGroups", 1);

        for (int i = 0; i < energyGroups_; i++)
        {
            fluxes_.append
            (
                new volScalarField
                (
                    IOobject
                    (
                        "flux"+Foam::name(i),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        (
                            energyGroups_ == 1 ?
                            IOobject::NO_WRITE :
                            IOobject::AUTO_WRITE
                        )
                    ),
                    (1.0/energyGroups_)*oneGroupFlux_
                )
            );
            fluxes_[i].correctBoundaryConditions();
        }
    }
    else if (!restartFlux)
    {
        oneGroupFlux_ *= 0.0;
        forAllConstIter
        (
            PtrList<volScalarField>,
            fluxes_,
            iter
        )
        {
            const volScalarField& fluxi(iter());
            oneGroupFlux_ += fluxi;
        }
        oneGroupFlux_.correctBoundaryConditions();

    }
    //  Update the initOneGroupFlux related quantities after possible
    //  changes in the oneGroupFlux (liquid fuel). On a restart of a
    //  liquid-fuel transient, initOneGroupFlux (the flux shape of the
    //  precursor source) was read from the restart time instead: only the
    //  derived quantities are updated
    if (liquidFuel_)
    {
        IOobject initOneGroupFluxHeader
        (
            "initOneGroupFlux",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ
        );
        if
        (
            !restart_
         || !initOneGroupFluxHeader.typeHeaderOk<volScalarField>(true)
        )
        {
            liquid_->setInitOneGroupFlux(oneGroupFlux_);
        }
        else
        {
            liquid_->normaliseInitOneGroupFlux();
        }
    }

    //  Read real precursors if present, they only get re-scaled by
    //  pointKinetic results
    label i = 0;
    while (true)
    {
        word precName = "prec"+Foam::name(i);

        IOobject precHeader
        (
            precName,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ
        );

        if (precHeader.typeHeaderOk<volScalarField>(true))
        {
            prec_.append
            (
                new volScalarField
                (
                    IOobject
                    (
                        precName,
                        mesh.time().timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh
                )
            );
            i++;
        }
        else
        {
            break;
        }
    }

    //  With solid fuel prec<k> is rescaled with the precursor power of
    //  delayed group k: warn when the numbers differ
    const label nPrec(prec_.size());
    const label nGroups(prke_.nDelayedGroups());
    if (!liquidFuel_ && nPrec > nGroups)
    {
        WarningInFunction
            << nPrec << " precursor fields prec<k> read from time "
            << mesh.time().timeName() << " and " << nGroups
            << " delayed groups in Beta of nuclearData: prec" << nGroups
            << " to prec" << nPrec - 1 << " have no delayed group and are"
            << " not rescaled; prec<k> of a lower k is rescaled with the"
            << " precursor power of group k" << endl;
    }
    else if (!liquidFuel_ && nPrec > 0 && nPrec < nGroups)
    {
        WarningInFunction
            << nPrec << " precursor fields prec<k> read from time "
            << mesh.time().timeName() << " and " << nGroups
            << " delayed groups in Beta of nuclearData: prec<k> is"
            << " rescaled with the precursor power of group k, although the"
            << " two group structures differ" << endl;
    }

    //  Reactivity terms of the reactivityFeedback block of nuclearData,
    //  after those of the flat keywords: built once the fields of the
    //  solver exist, since a term creates a field that the region lacks
    feedback_.addBlockTerms(nuclearData_);

    //  Initial beam parameters of the external source
    source_.printInitialBeam();

    //  Some notes on modelling choices, for clarity
    Info<< "The pointKinetics neutronics model currently computes average "
        << "perturbed values for feedback fields (T fuel, cladding, etc.) "
        << "by weighting those over oneGroupFlux. This is not technically "
        << "correct as they should be weighted also via the adjoint flux."
        << "This will be addressed in future updates, but given that the "
        << "adjoint flux is equal to the flux if dealing with only one energy "
        << "group, this is deemed fine for now." << endl;

    //  Report the restart state read from reactorState (setRestartState)
    if (restart_)
    {
        DynamicList<word> restored;
        for
        (
            const word key :
            {
                "fissionPower", "powerTarget", "externalSourcePowerRef",
                "externalSourceModulation", "powerRecord", "GEMReferencePhi"
            }
        )
        {
            if (reactorState_.found(key, keyType::LITERAL))
            {
                restored.append(key);
            }
        }
        Info<< "pointKinetics: restart state read from reactorState: "
            << flatOutput(restored) << endl;
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::pointKineticNeutronics::setRestartState()
{
    //  All read back by the constructor on a restart (power is also the
    //  target power of the eigenvalue solvers)
    reactorState_.set("power", power_);

    //  fissionPower (also the restart marker), and for solid fuel the
    //  precursor powers
    prke_.write(reactorState_, !liquidFuel_);

    //  External source state
    source_.write(reactorState_);

    //  GEM reference flow, established at the first solve of the transient
    feedback_.writeRestartState(reactorState_);
}


void Foam::solvers::pointKineticNeutronics::correctPhysics()
{
    // Power at the start of the time step, for the time-step control (set
    // by the first call of the step)
    storeStepStartPower();

    if (!liquidFuel_)
    {
        solveSolidFuel();
    }
    else
    {
        solveLiquidFuel();
    }
}

// ************************************************************************* //
