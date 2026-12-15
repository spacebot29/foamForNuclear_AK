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
    Foam::solvers::pointKineticNeutronics

Description
    Run-time selectable point-kinetics neutronics solver
    [@RADMAN2022108891], for solid and liquid fuel
    [@HABTEMARIAM2024110237], selected as pointKinetics in regionSolvers of
    system/regionsDict. Transient mode only: with eigenvalueNeutronics true
    the constructor stops with an error. The solver has no cross sections
    and no spatial solution: the flux shape is the one read at the start,
    and the fields of the region are rescaled with the computed powers
    (powerFieldScaler).

    Each solve is one implicit Euler step (prkeIntegrator) from the values
    \f$P_f^n\f$, \f$C_k^n\f$ at the start of the time step, for the fission
    power \f$P_f\f$ and the precursor powers \f$C_k\f$ [W]:
    \f[
        \frac{P_f - P_f^n}{\Delta t}
          = \frac{\rho - \zeta - \beta}{\Lambda} P_f
          + \sum_k \lambda_k C_k + \frac{S}{\Lambda} ,
        \qquad
        \frac{C_k - C_k^n}{\Delta t}
          = \frac{\beta_k}{\Lambda} P_f - \lambda_k C_k ,
        \qquad
        \rho = \rho_{eq} + \sum_j \rho_j
    \f]
    with the prompt generation time \f$\Lambda\f$, \f$\beta_k\f$ and
    \f$\lambda_k\f$ of nuclearData, \f$\beta = \sum_k \beta_k\f$, the
    subcritical index \f$\zeta\f$ and the source power \f$S\f$ of
    externalNeutronSource (0 without the source). The reactivity is the
    reactivity \f$\rho_{eq}\f$ removed by the drift of the precursors
    (liquid fuel; 0 with solid fuel) plus the terms \f$\rho_j\f$ of
    pointKineticsFeedback (dopplerFeedback, linearFieldFeedback,
    drivelineFeedback, GEMFeedback, timeProfileReactivity), given by the
    reactivityFeedback block of nuclearData or by the flat keywords of
    earlier versions; the terms on fields use averages weighted by the
    square of oneGroupFlux. The total power is \f$P = P_f + P_d\f$, with
    the decay power \f$P_d\f$ of decayPowerTimeProfile (reactorState; 0
    without it). With liquid fuel the precursor powers come from transport
    equations of the precursors carried by the fuel
    (liquidFuelPointKinetics), iterated with \f$P_f\f$ in each solve.

    Files read: constant/<region>/nuclearData (required: kinetic
    parameters, reactivity terms, flux shape, liquid-fuel entries; no
    states), constant/<region>/neutronicsProperties (mode flags,
    liquid-fuel options, fastNeutrons for the flat Doppler term),
    <time>/uniform/reactorState (power required; decay power,
    subcriticality, references and restart state; written at every write
    time), constant/<region>/externalSource (with externalSourceNeutronics
    true) and, with liquid fuel, system/<region>/fvSolution
    (neutronTransport: neutronIterationResidual, default 1e-5, and
    maxNeutronIterations, default 10; the solver of precPKStar<k>) and
    system/<region>/fvSchemes (div(phi_,precStar_)).

    Fields, besides those of neutronics:
    \table
        Name             | Unit   | Read       | Written
        flux<g>          | 1/m2/s | if present | if read, or energyGroups > 1
        prec<k>          | 1/m3   | if present | if read
        defaultPrec      | 1/m3   | if present | yes
        precPKStar<k>    | W/m3   | if present | liquid fuel
        precPK<k>        | W/m3   | if present | liquid fuel
        initOneGroupFlux | 1/m2/s | if present | liquid fuel
    \endtable
    Without flux<g> files the solver creates energyGroups (nuclearData,
    default 1) fields equal to oneGroupFlux divided by their number, after
    setting oneGroupFlux by zone from initialOneGroupFluxByZone of
    nuclearData when present; with them, oneGroupFlux is their sum. On a
    restart the oneGroupFlux read is kept (neither set by zone nor summed).
    defaultPrec is the initial value of precPKStar<k> and precPK<k>
    (liquid fuel). The liquid-fuel fields U, alpha, nut and mu are those of
    liquidFuelTransport.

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

External reactivity from an FMU in nuclearData: a time profile of type
fmi (externalReactivityNameFromFMU, in older inputs, is read by no code and
gives a warning):
\verbatim
    externalReactivityTimeProfile
    {
        type            fmi;
        nameFromFMU     gfExtReact;
        initialValue    0.0;
    }
\endverbatim

Optional external neutron source file "externalSource", active with
externalSourceNeutronics true in neutronicsProperties (isExternalSource,
in older inputs, is read by no code and gives a warning)
\verbatim
    //- External source mode
    externalSourceMode  transient; // powerMonitoring // transient

    //- Beam energy per source particle
    beamEnergy          1.28160e-10; // [J/proton], 800 MeV/proton

    //- Neutron yield of the spallation of proton on heavy metal
    nuSource            15.5; // [neutron/proton]

    //- External modulation time profile (time, modulation factor); a
    //  value from an FMU through type fmi and nameFromFMU
    //  (externalSourceModulationNameFromFMU, in older inputs, is read by
    //  no code and gives a warning)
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
The fields flux<g>, oneGroupFlux and prec<k> are rescaled to the powers of
the solve in the time steps that are written (powerFieldScaler), so that the
written files match reactorState; between write times they keep the
amplitude of the last write time or of the start.


\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland)

\contribution
    Brenton Holladay <brent10@tamu.edu>, Texas A&M University (USA): decay
    power with liquid fuel;
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    solver steps as member functions and classes

SourceFiles
    pointKineticNeutronics.C

\par Documentation
    pointKineticNeutronics.yaml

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
namespace solvers
{

/*---------------------------------------------------------------------------*\
                   Class pointKineticNeutronics Declaration
\*---------------------------------------------------------------------------*/

class pointKineticNeutronics
:
    public neutronics
{
protected:

    // Protected Data

        //- Dictionary "nuclearData" of constant/<region>: kinetics
        //  parameters, reactivity feedback and initial flux shape; must be
        //  read
        IOdictionary nuclearData_;

        //- Fluid region of the liquid-fuel precursor flux and of the GEM
        //  term of the flat keywords (readFluidRegionName())
        const word fluidRegionName_;

        //- True on a restart of this solver: reactorState holds the state
        //  stored by setRestartState in an earlier run (marked by
        //  fissionPower)
        const bool restart_;

        //- Total power [W], sum of fission power and decay power
        scalar power_;

        //- Decay power [W], from decayPowerTimeProfile_
        scalar decayPower_;

        //- Decay power [W] in time, decayPowerTimeProfile of reactorState;
        //  optional
        timeProfile decayPowerTimeProfile_;

        //- Fission power at the start of the run [W], from
        //  initialFissionPower(); sets decayPower_ at the start time
        const scalar initialFissionPower_;

        //- External neutron source (with externalSourceNeutronics); its
        //  subcritical index enters the point-kinetics equations also
        //  without a source, with a warning at construction
        neutronicsModels::externalNeutronSource source_;

        //- Reactivity [-] of the liquid-fuel precursor drift, beta minus
        //  the beta with recirculation, which keeps the initial state
        //  steady: computed by the precursor initialisation
        //  (initPrecursorsLiquidFuel) or read from reactorState
        //  precEquilibriumReactivity; 0 for solid fuel
        scalar precEquilibriumReactivity_;

        //- Total reactivity [-] of the last solve
        scalar totalReactivity_;

        //- Point-kinetics equations: fission power and precursor powers
        neutronicsModels::prkeIntegrator prke_;

        //- Time index of the last solve, to detect a new time step
        label timeIndex_;

        //- Template "defaultPrec" [1/m3] of the precursor fields of liquid
        //  fuel; read if present, written
        volScalarField defaultPrec_;

        //- Reactivity feedback: the reactivity terms and the cell masks of
        //  their averages
        neutronicsModels::pointKineticsFeedback feedback_;

        //- Number of energy groups (for scaling fluxes of a possibly
        //  existing previous simulation)
        label energyGroups_;

        //- Neutron flux [1/m2/s] per energy group, rescaled by the power
        //  at the write times
        PtrList<volScalarField> fluxes_;

        //- Delayed neutron precursors per precursor group, rescaled by the
        //  precursor powers at the write times
        PtrList<volScalarField> prec_;

        //- Fields rescaled with the computed powers: power densities and
        //  the power fields of other regions (updatePowerFields) after each
        //  solve, fluxes and precursors at the write times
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
        //  power. Rescales the fluxes and precursors by the ratio of the new
        //  fission power and precursor powers to those of the previous
        //  solve (the powers the fields represent), the power densities and
        //  the fields of updatePowerFields by that of the total power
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


public:

    //- Runtime type information
    TypeName("pointKinetics");


    // Constructors

        //- Construct from the mesh of the neutronics region
        explicit pointKineticNeutronics(dynamicFvMesh& mesh);

        //- No copy construct
        pointKineticNeutronics(const pointKineticNeutronics&) = delete;

        //- No copy assignment
        void operator=(const pointKineticNeutronics&) = delete;


    //- Destructor
    virtual ~pointKineticNeutronics() = default;


    // Member Functions

        //- Effective multiplication factor [-] from the total reactivity,
        //  1/(1 - rho)
        virtual scalar keff() const override
        {
            return 1.0/(1.0-totalReactivity_);
        }

        //- Store in reactorState the state that a restart needs to resume
        //  the transient (power, fission power, precursor powers, external
        //  source state, GEM reference flow). Called at the end of each
        //  solve, so that reactorState (AUTO_WRITE) is current whenever it
        //  is written; the constructor reads the state back on a restart
        void setRestartState();

        //- Solve pointKinetics: solveSolidFuel() or solveLiquidFuel()
        virtual void correctPhysics() override;


    // Access

        //- Neutron flux [1/m2/s] per energy group, with the amplitude of
        //  the last write time (or of the start)
        virtual const PtrList<volScalarField>& fluxes() const override
        {
            return fluxes_;
        }

        //- Delayed neutron precursors per precursor group, with the
        //  amplitude of the last write time (or of the start)
        virtual const PtrList<volScalarField>& precursors() const override
        {
            return prec_;
        }

        //- Total power [W]
        virtual scalar power() const override
        {
            return power_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
