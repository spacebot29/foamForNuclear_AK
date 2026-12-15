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

#include "externalNeutronSource.H"
#include "readReactorStateList.H"
#include "interpolationTable.H"
#include "SubList.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::neutronicsModels::externalNeutronSource::setBeamParameters()
{
    if (intrinsicGain_ > 0)
    {
        beamPower_ = power_/intrinsicGain_;
        beamIntensity_ = beamPower_/beamEnergy_;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::externalNeutronSource::externalNeutronSource
(
    const dictionary& externalSource,
    const dictionary& reactorState,
    const dictionary& nuclearData,
    const bool active,
    const bool restart,
    const scalar power,
    const scalar initialFissionPower
)
:
    active_(active),
    mode_(externalSource.getOrDefault<word>("externalSourceMode", "")),
    subcriticalIndex_
    (
        reactorState.getOrDefault<scalar>("subcriticalIndex", 0.0)
    ),
    ksrc_(reactorState.getOrDefault<scalar>("ksrc", 1.0)),
    nuFission_(nuclearData.getOrDefault<scalar>("nuFission", 0.0)),
    nuSource_(0.0),
    energyPerFission_
    (
        nuclearData.getOrDefault<scalar>("energyPerFission", 0.0)
    ),
    beamEnergy_(0.0),
    intrinsicGain_(0.0),
    modulation_
    (
        restart
      ? reactorState.getOrDefault<scalar>
        (
            "externalSourceModulation",
            1.0,
            keyType::LITERAL
        )
      : 1.0
    ),
    power_(0.0),
    powerOld_(0.0),
    powerRef_(0.0),
    beamPower_(0.0),
    beamIntensity_(0.0),
    powerTarget_
    (
        restart
      ? reactorState.getOrDefault<scalar>
        (
            "powerTarget",
            power,
            keyType::LITERAL
        )
      : power
    ),
    powerRecord_(),
    modulationFactor_
    (
        externalSource.getOrDefault<scalar>("modulationFactor", 0.0)
    ),
    powerModulationDelay_
    (
        externalSource.getOrDefault<scalar>("powerModulationDelay", 0.0)
    )
{
    if (!active_)
    {
        // The subcritical index enters the power equation of both fuel
        // types also without a source (prkeIntegrator); ksrc does not
        if (subcriticalIndex_ != 0)
        {
            WarningInFunction
                << "subcriticalIndex " << subcriticalIndex_
                << " in reactorState and externalSourceNeutronics false in "
                << "neutronicsProperties: the index enters the point-kinetics"
                << " equations (a subcriticality of " << subcriticalIndex_*1e5
                << " pcm) without a source term, so the reactor is "
                << "subcritical without a source. Set "
                << "externalSourceNeutronics true to add the source, or "
                << "delete subcriticalIndex from reactorState" << endl;
        }

        return;
    }

    nuSource_ = externalSource.getOrDefault<scalar>("nuSource", 0.0);

    beamEnergy_ = externalSource.getOrDefault<scalar>("beamEnergy", 0.0);

    //  Check external source mode key word
    if (mode_ != "transient" && mode_ != "powerMonitoring")
    {
        FatalErrorInFunction
            << mode_ << " is not an allowed key word. "
            << "Please use for externalSourceMode:\n"
            << "  transient       : user modulation of the source\n"
            << "  powerMonitoring : source power modulation to keep "
            << "subcritical power constant"
            << exit(FatalError);
    }

    //  The power record of powerMonitoring is empty at a fresh start and
    //  read back from reactorState on a restart (see write())
    if (mode_ == "powerMonitoring" && restart)
    {
        powerRecord_ =
            readReactorStateList<List<Tuple2<scalar, scalar>>>
            (
                reactorState,
                "powerRecord",
                List<Tuple2<scalar, scalar>>()
            );
    }

    //  Intrinsic gain computation
    if (nuFission_ > 0 && beamEnergy_ > 0)
    {
        intrinsicGain_ =
            energyPerFission_*nuSource_ / (nuFission_*beamEnergy_);
    }
    else if
    (
        nuFission_ < 0
     || beamEnergy_ < 0
     || energyPerFission_ < 0
     || nuSource_ < 0
    )
    {
        FatalErrorInFunction
            << "nuFission, beamEnergy, energyPerFission and nuSource must "
            << "be positive !"
            << exit(FatalError);
    }

    //  Subcriticality factors computation
    const bool isKsrcDefined = reactorState.found("ksrc");
    const bool isSubcriticalIndexDefined =
        reactorState.found("subcriticalIndex");
    if (!isKsrcDefined && isSubcriticalIndexDefined)
    {
        ksrc_ = 1. / (subcriticalIndex_ + 1.);
    }
    else if (isKsrcDefined && !isSubcriticalIndexDefined)
    {
        subcriticalIndex_ = (1. - ksrc_) / ksrc_;
    }

    //  External source power computation for steady-state configuration.
    //  On a restart the reference is read back from reactorState: it refers
    //  to the fission power at the start of the transient, not to the one
    //  at the restart time
    if (subcriticalIndex_ != 0)
    {
        powerRef_ = subcriticalIndex_ * initialFissionPower;
        if (restart)
        {
            reactorState.readIfPresent
            (
                "externalSourcePowerRef",
                powerRef_,
                keyType::LITERAL
            );
        }
        power_ = powerRef_*modulation_;

        //  Beam parameters
        setBeamParameters();
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::neutronicsModels::externalNeutronSource::correct
(
    const scalar t,
    const bool newTimeStep,
    const scalar totalPower,
    const scalar deltaT,
    timeProfile& modulationProfile
)
{
    if (!active_)
    {
        power_ = 0.0;
        return;
    }

    if (mode_ == "transient")
    {
        if (modulationProfile.valid())
        {
            modulation_ = modulationProfile.value(t);
        }
    }
    else if (mode_ == "powerMonitoring")
    {
        // The power record and the source modulation are updated once per
        // time step, at its first solve, from the power at the end of the
        // previous step, recorded at the time of that power (t - deltaT;
        // it was stamped with t, which delayed the look-up by one more
        // step). The other Picard sweeps of the step keep them (the
        // modulation used to be multiplied at every sweep)
        if (newTimeStep)
        {
            powerRecord_.append
            (
                Tuple2<scalar, scalar>(t - deltaT, totalPower)
            );

            scalar powerDelayed
            (
                interpolationTable<scalar>::interpolateValue
                (
                    powerRecord_,
                    t - powerModulationDelay_
                )
            );

            // Drop the entries that no later look-up can reach (look-up
            // times only grow): the look-ups are unchanged, and the record,
            // which is part of the restart state, stays bounded
            label firstNeeded = 0;
            forAll(powerRecord_, i)
            {
                if (powerRecord_[i].first() <= t - powerModulationDelay_)
                {
                    firstNeeded = i;
                }
            }
            if (firstNeeded > 0)
            {
                powerRecord_ = List<Tuple2<scalar, scalar>>
                (
                    SubList<Tuple2<scalar, scalar>>
                    (
                        powerRecord_,
                        powerRecord_.size() - firstNeeded,
                        firstNeeded
                    )
                );
            }

            modulation_ = modulation_*
            (
                1.
              + modulationFactor_*(powerTarget_ - powerDelayed)
               /powerTarget_*deltaT
            );
        }
    }

    // Update source strength
    power_ = powerRef_*modulation_;

    setBeamParameters();
}


void Foam::neutronicsModels::externalNeutronSource::storeOldValues()
{
    powerOld_ = power_;
}


void Foam::neutronicsModels::externalNeutronSource::write
(
    dictionary& reactorState
) const
{
    if (active_)
    {
        reactorState.set("powerTarget", powerTarget_);
        reactorState.set("externalSourcePowerRef", powerRef_);
        reactorState.set("externalSourceModulation", modulation_);

        //  Bounded: correct() drops the entries that no later look-up uses
        if (mode_ == "powerMonitoring")
        {
            reactorState.set("powerRecord", powerRecord_);
        }
    }
}


void Foam::neutronicsModels::externalNeutronSource::printInitialBeam() const
{
    if (active_ && subcriticalIndex_ != 0)
    {
        Info<< "Beam initial parameters\n"
            << "    " << beamPower_ << " W\n"
            << "    " << beamIntensity_*1.602176634e-19 << " A"
            << endl;
    }
}


void Foam::neutronicsModels::externalNeutronSource::printInfo() const
{
    if (active_)
    {
        Info<< "    -> subcriticalIdx = " << (subcriticalIndex_*1e5) << " pcm"
            << nl
            << "    extSrcPower         = " << power_ << " W"
            << nl
            << "    extSrcBeamPower     = " << beamPower_
            << " W" << nl
            << "    extSrcBeamIntensity = "
            << beamIntensity_*1.602176634e-19 << " A" << nl
            << "    extSrcModulation    = " << modulation_
            << endl;
    }
}


// ************************************************************************* //
