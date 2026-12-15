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


Class
    Foam::neutronicsModels::externalNeutronSource

Description
    External neutron source of the pointKinetics solver (subcritical
    systems, e.g. accelerator-driven): the source power \f$S\f$ [W] of the
    point-kinetics equations, the subcritical index \f$\zeta\f$ and the
    beam parameters.

    \f[
        S = m_I \, S_{ref} , \qquad S_{ref} = \zeta P_f(t_0)
    \f]

    with the modulation \f$m_I\f$: in transient mode the value of
    externalSourceModulationTimeProfile (externalSource), in
    powerMonitoring mode a modulation that keeps the power at its target,
    updated once per time step from the power at the time
    powerModulationDelay earlier,

    \f[
        m_I \leftarrow m_I \left(1 + k_m \frac{P_{target} - P(t - \tau)}
            {P_{target}} \Delta t\right)
    \f]

    The beam power is \f$P_{src} = S/G_0\f$, with the intrinsic gain
    \f$G_0 = E_f \nu_{src}/(\nu_f E_{beam})\f$, and the beam intensity
    \f$I_{src} = P_{src}/E_{beam}\f$. \f$\zeta\f$ is reactorState
    subcriticalIndex, or \f$(1 - k_{src})/k_{src}\f$ from reactorState ksrc;
    it enters the point-kinetics equations also without a source (a
    non-zero subcriticalIndex without the source gives a warning at
    construction).

    Reads externalSourceMode, modulationFactor, powerModulationDelay,
    nuSource and beamEnergy from externalSource, nuFission and
    energyPerFission from nuclearData, and on a restart the source state of
    reactorState; writes powerTarget, externalSourcePowerRef,
    externalSourceModulation and (powerMonitoring) powerRecord into
    reactorState.

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the code was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    class for the external source

SourceFiles
    externalNeutronSource.C

\par Documentation
    externalNeutronSource.yaml

\*---------------------------------------------------------------------------*/

#ifndef externalNeutronSource_H
#define externalNeutronSource_H

#include "dictionary.H"
#include "Tuple2.H"
#include "timeProfile.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                    Class externalNeutronSource Declaration
\*---------------------------------------------------------------------------*/

class externalNeutronSource
{
    // Private Data

        //- True with an external source (externalSourceNeutronics of
        //  neutronicsProperties)
        const bool active_;

        //- External source mode
        //  - transient: user input power variation by modulation
        //  - powerMonitoring: adapt source power to keep subcritical power
        //    constant
        //  (a string: the message for a wrong mode prints it quoted)
        const string mode_;

        //- Anti-reactivity due to the subcritical configuration of the
        //  core, zeta [-]
        scalar subcriticalIndex_;

        //- ksrc of the system [-]. Allows to compute the subcritical index
        //  in case it is not provided
        scalar ksrc_;

        //- Average number of neutrons generated by fission [-]
        const scalar nuFission_;

        //- Average number of neutrons generated by a source particle
        //  (e.g. spallation) [-]
        scalar nuSource_;

        //- Average energy released per fission [J]
        const scalar energyPerFission_;

        //- Energy of the particles of the beam [J], for a source from a
        //  particle accelerator
        scalar beamEnergy_;

        //- Intrinsic gain G_0 = energyPerFission nuSource/(nuFission
        //  beamEnergy) [-]
        scalar intrinsicGain_;

        //- Source modulation m_I [-]
        scalar modulation_;

        //- External source power S [W]
        scalar power_;

        //- External source power of the time step, stored at its first
        //  solve (transient mode: modulation at the end of the step) [W]
        scalar powerOld_;

        //- Reference source power zeta P_f(t0) [W]
        scalar powerRef_;

        //- Beam power P_src [W]
        scalar beamPower_;

        //- Beam intensity I_src [1/s]
        scalar beamIntensity_;

        //- Power to target in powerMonitoring mode [W]
        scalar powerTarget_;

        //- Record (time [s], power [W]) of the subcritical power in
        //  powerMonitoring mode
        List<Tuple2<scalar, scalar>> powerRecord_;

        //- Modulation factor that sets the efficiency of the source power
        //  modulation, k_m [1/s]
        const scalar modulationFactor_;

        //- Delay between the power of the subcritical system and the
        //  external source modulation [s]
        const scalar powerModulationDelay_;


    // Private Member Functions

        //- Set the beam power and intensity from the source power
        void setBeamParameters();


public:

    // Constructors

        //- Construct from the externalSource dictionary, the restart state
        //  of reactorState, nuclearData, the external source flag, the
        //  restart flag, the total power [W] and the fission power at the
        //  start of the run [W]; without the source, warn when
        //  reactorState gives a non-zero subcriticalIndex
        externalNeutronSource
        (
            const dictionary& externalSource,
            const dictionary& reactorState,
            const dictionary& nuclearData,
            const bool active,
            const bool restart,
            const scalar power,
            const scalar initialFissionPower
        );

        //- No copy construct
        externalNeutronSource(const externalNeutronSource&) = delete;

        //- No copy assignment
        void operator=(const externalNeutronSource&) = delete;


    //- Destructor
    ~externalNeutronSource() = default;


    // Member Functions

        //- Source modulation, source power and beam at time t [s]:
        //  transient mode, the value of modulationProfile at t;
        //  powerMonitoring mode, at the first solve of a time step
        //  (newTimeStep), the record of the total power totalPower [W] at
        //  the end of the previous step, stamped t - deltaT, and the update
        //  of the modulation over the time step deltaT [s]. The source
        //  power is 0 without a source
        void correct
        (
            const scalar t,
            const bool newTimeStep,
            const scalar totalPower,
            const scalar deltaT,
            timeProfile& modulationProfile
        );

        //- Store the source power as the value of the time step (first
        //  solve of a time step, after correct())
        void storeOldValues();

        //- Set the source state in reactorState (with a source):
        //  powerTarget, externalSourcePowerRef, externalSourceModulation
        //  and, in powerMonitoring mode, powerRecord
        void write(dictionary& reactorState) const;

        //- Print the initial beam power and intensity (with a source and a
        //  subcritical index not 0)
        void printInitialBeam() const;

        //- Print the subcritical index and the source lines of a solve
        //  (with a source)
        void printInfo() const;


    // Access

        //- Subcritical index zeta [-]
        scalar subcriticalIndex() const noexcept
        {
            return subcriticalIndex_;
        }

        //- External source power [W]
        scalar power() const noexcept
        {
            return power_;
        }

        //- External source power of the time step, stored at its first
        //  solve [W]
        scalar powerOld() const noexcept
        {
            return powerOld_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
