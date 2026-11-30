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

Class
    Foam::pointKineticNeutronics

Group
    none

Description
    Run-time selectable point-kinetic based neutronics solver [@RADMAN2022108891].
    This solver can be run in both solid and liquid fuel simulation [@HABTEMARIAM2024110237].
    It includes options for a time dependent external reactivity, and an external
    reactivity input coming from an FMU.

    The module solves the following point-kinetics equations:

    $$
    \begin{align}
        \frac{dP}{dt} & = \frac{\rho_{tot} - \zeta - \beta_{tot}}{\Lambda} P
            + \sum_{i=1}^N \lambda_i C_i + \frac{S}{\Lambda} \\
        \frac{dC_i}{dt} & = \frac{\beta_i}{\Lambda} P
            - \lambda_i C_i \quad \forall i \in [1; N]
    \end{align}
    $$

    $\rho_{tot}$: the total reactivity that can be decomposed as:

    $$
        \rho_{tot} =
            \begin{cases}
                \text{fast}    & -\alpha_D \ln\left( \frac{T_{fuel}}{T_{fuel}^{ref}} \right) \\
                \text{thermal} &  \alpha_D \left( \sqrt{T_{fuel}} - \sqrt{T_{fuel}^{ref}} \right)
            \end{cases}
            + \alpha_{fuel} (T_{fuel} - T_{fuel}^{ref})
            + \alpha_{clad} (T_{clad} - T_{clad}^{ref})
            + \alpha_{cool}^{T} (T_{cool} - T_{cool}^{ref})
            + \alpha_{cool}^{\rho} (\rho_{cool} - \rho_{cool}^{ref}) \\
            + \alpha_{struct} (T_{struct} - T_{struct}^{ref})
            + \alpha_{struct}^{mech} (T_{struct}^{mech} - T_{struct}^{mech,ref})
            + \rho_{driveline}
            + \rho_{GEM}
            + \rho_{boron}
            + \rho_{ext}
            + \rho_{ext}^{FMU}
    $$

\vartable
    P           | Core power
    C_i         | Precursor power
    S           | Optional external source power
    \beta_{tot} | Total delayed neutron fraction
    \beta_i     | Delayed neutron fraction for the ith delayed neutron precursor group
    \lambda_i   | Decay constant for the ith delayed neutron precursor group
    \Lambda     | Prompt generation lifetime
    \zeta       | Optional subcritical index
    S           | Optional external neutron source power
    \alpha_D             | Doppler feedback coefficient
    \alpha_{fuel}        | Fuel axial expansion feedback coefficient
    \alpha_{clad}        | Cladding temperature feedback coefficient
    \alpha_{cool}^{T}    | Coolant temperature feedback coefficient
    \alpha_{cool}^{\rho} | Coolant density coefficient
    \alpha_{struct}      | Core radial expansion feedback coefficient
    \alpha_{struct}^{mech} | Core expansion feedback coefficient from the mechanical mesh
    \rho_{driveline}     | Control rod driveline expansion reactivity contribution
    \rho_{boron}         | Boron concentration reactivity contribution
    \rho_{ext}           | External reactivity contribution
    \rho_{ext}^{FMU}     | External reactivity contribution from an FMU
\endvartable


Usage

Reactivity terms in nuclearData (pointKineticsFeedback; the flat keywords
of older versions, such as feedbackCoeffTFuel, still work):
\verbatim
    reactivityFeedback
    {
        Doppler
        {
            type            dopplerFeedback;
            field           TFuel;
            zones           (fuel);
            coefficient     5e-3;
            law             log;
        }
        TCool
        {
            type            linearFieldFeedback;
            field           TCool;
            coefficient     -2e-6;
        }
    }
\endverbatim

Example of time dependant source entries:
\verbatim
    //- Optional time dependant external reactivity time profile
    externalReactivityTimeProfile
    {
        type        table;
        startTime   100;
        table       table
        (
            (   0   0)
            (   1   0.0005767131    ) //- i.e. 57.67131 pcm
        );
    }

    //- Optional time dependant boron reactivity time profile
    boronReactivityTimeProfile
    {
        type        table;
        table       table
        (
            (   100   0   )
            (   101   1e-5   )
        );
    }
\endverbatim

Optional external reactivity input from FMU in nuclearData file.
The default initial value is 0.
\verbatim
    externalReactivityNameFromFMU   gfExtReact;
\endverbatim

Optional external neutron source file "externalSource"
\verbatim
    //- If true, add the external source to the point-kinetics equations
    isExternalSource    true;

    //- External source mode
    externalSourceMode  transient; // powerMonitoring // transient

    //- Beam energy per source particle
    beamEnergy          1.28160e-10; // [J/proton], 800 MeV/proton

    //- Neutron yield of the spallation of proton on heavy metal
    nuSource            15.5; // [neutron/proton]

    //- Optional external source input from FMU in externalSource file.
    //- The externalSourceMode must be set to transient. The default initial value
    //-is 1.
    externalSourceModulationNameFromFMU     gfExternalSourceMod;

    //- External modulation time profile (time, modulation factor)
    externalSourceModulationTimeProfile
    {
        type        table;
        startTime   150;
        table       table
        (
            (0      1)
            (20     2)
        );
    }
\endverbatim

Restart: the state of the point kinetics (power, fission power, precursor
powers, external source reference, modulation and power record, GEM reference
flow) is kept in uniform/reactorState (setRestartState), next to the reference
feedback state; liquid fuel also writes the field initOneGroupFlux. The
constructor reads it back when reactorState has fissionPower, and then keeps
the oneGroupFlux read. The reactorState entries are text with writePrecision
digits: with writePrecision 17 the point-kinetics state is restored exactly.


SourceFiles
    pointKineticNeutronics.C

\mainauthor of this file (and associated .C file):
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>, EPFL (Switzerland);
    Thomas Guilbaud <thomas.guilbaud@epfl.ch>, EPFL/Transmutex SA (Switzerland)

\contribution
    Brenton Holladay <brent10@tamu.edu>, Texas A&M University (USA): decay
    power with liquid fuel

\*---------------------------------------------------------------------------*/

#ifndef pointKineticNeutronics_H
#define pointKineticNeutronics_H

#include "neutronics.H"
#include "prkeIntegrator.H"
#include "externalNeutronSource.H"
#include "powerFieldScaler.H"
#include "liquidFuelPointKinetics.H"
#include "pointKineticsFeedback.H"
#include "timeProfile.H"
#include "dynamicFvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers{

/*---------------------------------------------------------------------------*\
                          Class pointKineticNeutronics Declaration
\*---------------------------------------------------------------------------*/

class pointKineticNeutronics
:
    public neutronics
{
protected:

    //-
    IOdictionary nuclearData_;

    //- True on a restart of this solver: reactorState holds the state
    //  stored by setRestartState in an earlier run (marked by fissionPower)
    const bool restart_;

    //- Total power, sum of fission power and decay power
    scalar power_;

    //- Decay power [W], from decayPowerTimeProfile_
    scalar decayPower_;

    //- Optional decay power
    timeProfile decayPowerTimeProfile_;

    //- Fission power at the start of the run [W], from
    //  initialFissionPower(); sets decayPower_ at the start time
    const scalar initialFissionPower_;

    //- External neutron source (with externalSourceNeutronics); its
    //  subcritical index enters the point-kinetics equations also without
    //  a source
    neutronicsModels::externalNeutronSource source_;

    //- Used to set an initial steady state for liquid fuel
    scalar precEquilibriumReactivity_;

    //-
    scalar totalReactivity_;

    //- Point-kinetics equations: fission power and precursor powers
    neutronicsModels::prkeIntegrator prke_;

    //- Old time power, to be used to calculate derivatives, as well as
    //  timeIndex to check if time step has changed (can't think of a
    //  better way to get something equivalent to the finalInnerIter flag)
    label timeIndex_;
    scalar powerOld_;

    // default precursor field. Only used for liquid fuel
    volScalarField defaultPrec_;

    //- Reactivity feedback: the reactivity terms and the cell masks of
    //  their averages
    neutronicsModels::pointKineticsFeedback feedback_;

    //- Number of energy groups (for scaling fluxes of a possibly existing
    //  previous simulation)
    label energyGroups_;

    //- Group-wise fluxes
    PtrList<volScalarField> fluxes_;

    //- Delayed-group-wise precursor concentrations
    PtrList<volScalarField> prec_;

    //- Fields rescaled after each solve: fluxes, power densities,
    //  precursors and the power fields of other regions (updatePowerFields)
    neutronicsModels::powerFieldScaler scaler_;

    //- Liquid-fuel precursors (precPK<k>, precPKStar<k>), flux shape of
    //  their source and fuel cells; empty for solid fuel
    autoPtr<neutronicsModels::liquidFuelPointKinetics> liquid_;


    // Protected Member Functions

        //- Fission power at the start of the run [W]: reactorState
        //  fissionPower on a restart, else the total power power; with a
        //  decay power profile, sets decayPower to its value at the start
        //  time and, except on a restart, subtracts it from the power
        static scalar initialFissionPower
        (
            const dictionary& reactorState,
            const bool restart,
            const scalar power,
            timeProfile& decayPowerTimeProfile,
            const Time& runTime,
            scalar& decayPower
        );

        //- Solid fuel: feedback references at the first solve, reactivity,
        //  external source and decay power at the current time, then one
        //  implicit Euler step of the point-kinetics equations for the
        //  fission power, the precursor powers and the external source
        //  power. Rescales the fluxes and precursors by the change of
        //  fission power and precursor powers, the power densities and the
        //  fields of updatePowerFields by the change of total power
        void solveSolidFuel();

        //- Liquid fuel: feedback references and reactivity as
        //  solveSolidFuel; with initPrecursorsLiquidFuel, at every solve of
        //  the first time step, the equilibrium precursors (pseudo time
        //  stepping or a steady solve) and the reactivity their drift
        //  removes; then the precursor transport equations (precPKStar<k>)
        //  and the fission power, iterated until the precursor residual is
        //  below neutronIterationResidual. Rescales the fluxes and the power
        //  fields as solveSolidFuel
        void solveLiquidFuel();

        //- Print the power, the reactivity terms, the external source and
        //  the feedback averages of a solve
        void printInfo() const;

private:

    //- Disallow default bitwise copy construct
    pointKineticNeutronics(const pointKineticNeutronics&);

    //- Disallow default bitwise assignment
    void operator=(const pointKineticNeutronics&);

public:

    //- Runtime type information
        TypeName("pointKinetics");

    //- Constructors

        //- Construct from mesh, read data from IOdictionaries
        pointKineticNeutronics(dynamicFvMesh& mesh);

    //- Destructor
        virtual ~pointKineticNeutronics(){}

    //- Member Functions

        //- Calc keff from reactivity
        virtual scalar keff() const override
        {
            return 1.0/(1.0-totalReactivity_);
        }

        //- Store in reactorState the state that a restart needs to resume
        //  the transient (power, fission power, precursor powers, external
        //  source state, GEM reference flow). Called at the end of each
        //  solve, so that reactorState (AUTO_WRITE) is current whenever it is
        //  written; the constructor reads the state back on a restart
        void setRestartState();

        //- Solve pointKinetics: solveSolidFuel() or solveLiquidFuel()
        virtual void correctPhysics() override;

        //- Access

            //- Return fluxes
            virtual const PtrList<volScalarField>& fluxes() const override
            {
                return fluxes_;
            };

            //- Return precursors
            virtual const PtrList<volScalarField>& precursors() const override
            {
                return prec_;
            };

            //- Return power
            virtual scalar power() const override
            {
                return power_;
            };
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
