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
    Brenton Holladay <brent10@tamu.edu>, Texas A&M University (USA):
    conservative precursor flux copied from the fluid alphaPhi, continuity
    correction of the liquid-fuel precursor equations, flux weight
    normalised over the fuel zones, decay power with liquid fuel, pseudo
    time stepping of the liquid-fuel precursor initialisation;
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland): rescaling
    of the fields of other regions (updatePowerFields)

\*---------------------------------------------------------------------------*/

#ifndef pointKineticNeutronics_H
#define pointKineticNeutronics_H

#include "neutronics.H"
#include "Function1.H"
#include "interpolationTable.H"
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

    //- Point kinetics operates on fissionPower
    scalar fissionPower_;

    //- Decay power [W], from decayPowerTimeProfile_
    scalar decayPower_;

    //- Optional decay power
    timeProfile decayPowerTimeProfile_;

    //- Due to whatever the user might please
    timeProfile externalReactivityTimeProfile_;

    //- External source mode
    //  - transient: user input power variation by modulation
    //  - powerMonitoring: adapt source power to keep subcritical power constant
    string externalSourceMode_;

    //- Anti-reactivity due to the subcritical configuration of the core. Also
    //  Noted as zeta
    scalar subcriticalIndex_;

    //- ksrc of the system. Allows to compute the subcritical-index in case it
    //  is not provided
    scalar ksrc_;

    //- Avg number of neutrons generated by fission
    scalar nuFission_;
    //- Avg number of neutrons generated by high energy reaction (e.g. spallation)
    scalar nuSource_;
    //- Avg energy released per fission
    scalar energyPerFission_;
    //- Energy of the particle beam in case external source from particle
    //  accelerator
    scalar beamEnergy_;

    // G_0 = energyPerFission*nuSource/(nuFission*beamEnergy)
    scalar intrinsicGain_;

    //- Source modulation value set by externalSourceModulationTimeProfile_ (m_I)
    scalar externalSourceModulation_;

    //- External source power (S)
    scalar externalSourcePower_;
    scalar externalSourcePowerOld_;
    scalar externalSourcePowerRef_;

    //- External source beam power (P_src)
    scalar externalSourceBeamPower_;

    //- External source beam intensity (I_src)
    scalar externalSourceBeamIntensity_;

    //- Power to target during subcritical powerMonitoring mode using the
    //  modulation of the external source
    scalar powerTarget_;

    //- Record of the subcritical power in case of the powerMonitoring mode.
    List<Tuple2<scalar, scalar>> powerRecordPtr_;

    //- Modulation factor to change the efficienty of the source power
    //  modulation (k_m)
    scalar modulationFactor_;

    //- Delay between the power of the subcritical system and the external
    //  source modulation
    scalar powerModulationDelay_;

    //- Used to set an initial steady state for liquid fuel
    scalar precEquilibriumReactivity_;

    //- Estimated value of Beta for liquid fuel
    scalar liquidFuelBeta_;

    //-
    scalar totalReactivity_;

    //-
    scalar promptGenerationTime_;

    //- Total effective delayed neutron fraction
    scalar beta_;

    //- Effective delayed fractions for each delayed group
    scalarList betas_;

    //- Decay constants for each delayed group
    scalarList lambdas_;

    //- Precursor "power" for each delayed group in W to be compatible with
    //  point kinetics being solved for power rather than neutron density
    scalarList precursorPowers_;

    //- Number of delayed groups
    label delayedGroups_;

    //- Old time power, precursorPowers to be used to calculate derivatives,
    //  as well as timeIndex to check if time step has changed (can't think
    //  of a better way to get something equivalent to the finalInnerIter flag)
    label timeIndex_;
    scalar powerOld_;
    scalar fissionPowerOld_;
    scalarList precursorPowersOld_;

    // default precursor field. Only used for liquid fuel
    volScalarField defaultPrec_;

    //- Feedback coefficients in 1/K (i.e. 1e5 pcm/K)
    scalar coeffTFuel_;
    scalar coeffTClad_;
    scalar coeffTCool_;
    scalar coeffRhoCool_;
    scalar coeffTStruct_;
    scalar coeffTStructMech_;

    //- Absolute driveline expansion coefficient in m/K
    scalar coeffDrivelineExp_;

    //- Optional Boron reactivity curve
    timeProfile boronReactivityTimeProfile_;

    //- Reference integral values for feedbacks
    scalar TFuelRef_;
    scalar TCladRef_;
    scalar TCoolRef_;
    scalar rhoCoolRef_;
    scalar TStructRef_;
    scalar TStructMechRef_;
    scalar TDrivelineRef_;

    //- True once the feedback references (T*Ref_, rhoCoolRef_; for liquid
    //  fuel also precEquilibriumReactivity_) are established, at the first
    //  solve of the run. Later solves of the first time step (Picard sweeps)
    //  keep them, instead of reading back the values that reactorState holds
    //  rounded to writePrecision
    bool feedbackRefsSet_;

    //- Initial flux
    volScalarField initOneGroupFlux_;

    //- Normalized initial flux
    volScalarField initOneGroupFluxN_;

    //- Integral of the square of the normalized flux
    scalar domainIntegratedInitOneGroupFluxN_;

    //- Number of energy groups (for scaling fluxes of a possibly existing
    //  previous simulation)
    label energyGroups_;

    //- Group-wise fluxes
    PtrList<volScalarField> fluxes_;

    //- Delayed-group-wise precursor concentrations
    PtrList<volScalarField> prec_;

    //- Delayed-group-wise precursor concentrations resulting from point
    //  kinetics calculations with liquid fuel. This second set of fields is
    //  necessary because the unit for precursors in point kinetics is power,
    //   instead of 1/m3
    PtrList<volScalarField> precPK_;//reconstructed based on porosity
    PtrList<volScalarField> precPKStar_;//solved for

    //- If true, fuel temperature feedback (Doppler) computed as
    //  deltaReactivity = -coeffDoppler*ln(TFuel/TFuelRef) with
    //  coeffDoppler being the Doppler constant. If false, Doppler feedback
    //  computed as deltaReactivity = coeffDoppler*(sqrt(TFuel) - sqrt(TFuelRef))
    bool fastNeutrons_;

    //- Doppler constant if doing fastNeutrons
    scalar coeffDoppler_;


    //- Field to mark where PRKEs should be produced
    volScalarField isFuel_;

    //- Fields to mark which cells are part of X and which aren't, used for
    //  computing the 0-D feedback values (TFuel, TStructures, etc...).
    //  Indeed, the spatial extent of these marker fields should reflect
    //  the spatial extent of the domain that was perturbed in neutronics
    //  calculations to compute feedback coefficients

    //- For TFuel and TCladding
    volScalarField fuelFeedbackCellField_;

    //- For rhoCoolant and TCoolant
    volScalarField coolFeedbackCellField_;

    //- For TStructures
    volScalarField structFeedbackCellField_;

    //- For TStructures from TM
    volScalarField structMechFeedbackCellField_;

    //- For the control rod driveline
    volScalarField drivelineFeedbackCellField_;

    //- Pairs of control rod insertion value (in m w.r.t. a reference) vs
    // reactivity in absolute units (i.e. 1e5 pcm)
    List<Pair<scalar>> controlRodReactivityMap_;

    //- Schmidt number. Only used for liquid fuel
    scalar ScNo_;

    //- Flag to initialize the concentration of precursors to their
    //  equilibrium value at the beginning of the simulation
    bool initPrecursorsLiquidFuel_;

    //- Pseudo time stepping parameters for precursor initialization
    //  Use per-precursor pseudo time stepping to improve numerical
    //  stability when initializing the precursor distribution
    labelList pseudoTimeSteps_;
    scalarList pseudoTimeStepSizes_;
    scalarList pseudoTimeRelaxations_;

    //- GEM related

    //- Reactivity map
    List<Pair<scalar>> GEMReactivityMap_;

    //- Reference height of sodium in GEM
    scalar GEMSodiumLevelRef_;

    //- Ref to volumetric flux on fluid mesh
    const surfaceScalarField* phiOrig_;

    //- Reference surface-integrated value of phi
    scalar intPhiRef_;

    //- True if intPhiRef_ was read from reactorState (restart), so that it
    //  is not re-established from the flow at the start of the run
    bool intPhiRefRestored_;

    //- Faces of GEMFlowFaceZone over which to compute integral flow
    //  values: the face label of an internal face, the index in its patch of
    //  a boundary face (see phiPatches_). Faces on empty patches, and faces
    //  on processor patches of which this processor is not the owner, are
    //  left out
    labelList phiFaces_;

    //- Patch of each of phiFaces_, -1 for an internal face
    labelList phiPatches_;

    //- Surface areas of the phiFaces_, with the sign of the face zone
    //  orientation (flipMap). They are computed once from the faceAreas()
    //  of the mesh
    scalarList phiMagSf_;


    // Protected Data Types

        //- Averages of the feedback fields at one solve, weighted by the
        //  square of oneGroupFlux over the cells of their feedback zones
        struct feedbackFieldValues
        {
            //- Fuel temperature [K] (fuelFeedbackZones)
            scalar TFuelValue;

            //- Cladding temperature [K] (fuelFeedbackZones)
            scalar TCladValue;

            //- Coolant temperature [K] (coolFeedbackZones)
            scalar TCoolValue;

            //- Coolant density [kg/m3] (coolFeedbackZones)
            scalar rhoCoolValue;

            //- Structure temperature [K] (structFeedbackZones)
            scalar TStructValue;

            //- Structure temperature from thermal-mechanics [K]
            //  (structMechFeedbackZones)
            scalar TStructMechValue;

            //- Structure temperature over the driveline [K]
            //  (drivelineFeedbackZones)
            scalar TDrivelineValue;
        };

        //- Terms of the total reactivity at one correctReactivity() call
        //  [-] (1 = 1e5 pcm), with the driveline expansion and the GEM
        //  sodium level they come from
        struct reactivityTerms
        {
            //- Doppler term (logarithmic law with fastNeutrons, else
            //  square root)
            scalar DopplerReactivity;

            //- Fuel temperature term
            scalar TFuelReactivity;

            //- Cladding temperature term
            scalar TCladReactivity;

            //- Coolant temperature term
            scalar TCoolReactivity;

            //- Coolant density term
            scalar rhoCoolReactivity;

            //- Structure temperature term
            scalar TStructReactivity;

            //- Structure temperature term from thermal-mechanics
            scalar TStructMechReactivity;

            //- Absolute driveline expansion [m]
            scalar drivelineExpValue;

            //- Driveline term, from controlRodReactivityMap
            scalar drivelineReactivity;

            //- GEM sodium level relative to GEMSodiumLevelRef [m]
            scalar GEMSodiumLevel;

            //- GEM term, from GEMReactivityMap
            scalar GEMReactivity;

            //- externalReactivityTimeProfile term
            scalar externalReactivity;

            //- boronReactivityTimeProfile term
            scalar boronReactivity;
        };


    // Protected Member Functions

        //- Averages of the feedback fields over their feedback zones,
        //  weighted by the square of oneGroupFlux
        feedbackFieldValues computeFeedbackFieldValues() const;

        //- Compute the reactivity terms from the given averages and set
        //  totalReactivity_ to precEquilibriumReactivity_ plus the terms.
        //  Evaluates the external and boron reactivity profiles at the
        //  current time
        reactivityTerms correctReactivity(const feedbackFieldValues& values);

        //- Update the precursor face flux phi of the liquid-fuel fields:
        //  copy of alphaPhi of the fluid region when its mesh matches the
        //  first cells and internal faces of this mesh, else the flux of
        //  U*alpha. The chosen path is logged once per run
        void updatePrecursorFlux();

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
        void printInfo
        (
            const feedbackFieldValues& values,
            const reactivityTerms& terms
        ) const;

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

        //- Update all the oneGroupFlux related quantities following changes in
        //  the oneGroupFlux after proper initialization
        void setInitOneGroupFlux();

        //- Update the quantities derived from initOneGroupFlux: its
        //  normalised shape and the fuel-weighted integral of its square
        void normaliseInitOneGroupFlux();

        //- Used to set the *FeedbackCellField fields
        void setCellField
        (
            volScalarField& feedbackCellField,
            const word& keyword
        );

        //- Set beam parameter from the external source power S
        void setBeamParameters();

        //- Compute driveline expansion reactivity from controlRod reactivity
        //  map given the absolute driveline expansion in meters
        scalar calcDrivelineReactivity(const scalar& drivelineExpansion);

        //- Integral flow through GEMFlowFaceZone (sum over all processors)
        scalar GEMZoneFlow() const;

        //- Compute GEM sodium height and their reactivity contributions
        Pair<scalar> calcGEMLevelAndReactivity();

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
