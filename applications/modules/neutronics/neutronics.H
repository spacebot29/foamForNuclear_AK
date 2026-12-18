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
    Foam::solvers::neutronics

Description
    Abstract base class of the neutronics solvers of a neutronics region:
    keff and target power, power densities, one-group flux, the fields
    mapped from the other regions for the cross sections and the reactivity
    feedback, the albedo work fields of the albedoSP3 boundary condition,
    the liquid-fuel fields, the time-step limit from the power change, the
    mesh deformation and the baffle-less copies of the mapped fields.
    Reference publications [@FIORINA201524] [@FIORINA201515226].

    With adjustTimeStep, each solver proposes the time step (maxDeltaT())
    \f[
        \Delta t_{new} = \min(f \, \Delta t, \Delta t_{max}) , \qquad
        f = \min\left(\frac{m}{v}, 1 + 0.1 \frac{m}{v}, 1.2\right) , \qquad
        v = \frac{|P - P_{old}|}{P_{old}}
    \f]
    with m = maxPowerVariation (default 0.025), \f$\Delta t_{max}\f$ =
    maxDeltaT of system/controlDict, P the total power after the last solve
    and \f$P_{old}\f$ that at the first call of the time step; in
    eigenvalue mode and in the first time step of a run, \f$\Delta t_{max}\f$.

    Files read: constant/<region>/neutronicsProperties (eigenvalueNeutronics,
    externalSourceNeutronics, liquidFuel; default false each),
    constant/<region>/externalSource (externalSourceModulationTimeProfile;
    optional), <time>/uniform/reactorState (keff, power; default 1 each;
    written), system/controlDict (maxDeltaT, maxPowerVariation,
    removeBaffles) and fluidRegionName (liquid fuel; default fluidRegion)
    from constant/<region>/nuclearData, else from neutronicsProperties, with
    a warning when both give different names. Keywords that no code reads
    give a warning at construction:
    model (neutronicsProperties), isExternalSource and
    externalSourceModulationNameFromFMU (externalSource), ROMAcceleration
    true (neutronTransport of fvSolution). Entries of earlier versions stop
    the run with FatalIOError naming their replacement: pTarget in
    reactorState (power) and liquidFuel in system/controlDict (liquidFuel
    in neutronicsProperties). reactorState belongs to the case
    (registered on Time), so a case has one neutronics region: the
    constructor of a second one stops with FatalError. The regionsDict
    entry mappings is read at every call of correctBaffleLessFields(). The
    mesh deformation (regionsDict meshDeformation) is deformMesh() of the
    base class solver.

    Fields, registered on the mesh of the neutronics region:
    \table
        Name                  | Unit    | Read (default)     | Written
        powerDensity          | W/m3    | if present (0)     | yes
        secondaryPowerDensity | W/m3    | if present (0)     | yes
        cellPowerDensity      | W/m3    | if present (0)     | yes
        secondaryCellPowerDensity | W/m3 | if present (0)    | yes
        oneGroupFlux          | 1/m2/s  | if present (1)     | yes
        TFuel, TClad, TCool   | K       | if present (0)     | yes
        rhoCool               | kg/m3   | if present (1e-15) | yes
        TStruct, TStructMech  | K       | if present (0)     | yes
        Dalbedo               | m       | no                 | no
        fluxStarAlbedo        | 1/m2/s  | no                 | no
    \endtable
    TFuel, TClad, TCool, rhoCool, TStruct and TStructMech are targets of
    the mappings of regionsDict. SN creates no Dalbedo and fluxStarAlbedo.

Usage
    In constant/<region>/neutronicsProperties, for keff calculation in a
    critical reactor:
    \verbatim
        eigenvalueNeutronics        true;
    \endverbatim

    For a subcritical reactor driven by an external neutron source
    (diffusionNeutronics and pointKineticNeutronics):
    \verbatim
        eigenvalueNeutronics        false;
        externalSourceNeutronics    true;
    \endverbatim

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland): author of this file and of neutronics.C

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    albedo work fields, liquid-fuel fields and time-step limit shared by
    the solvers

SourceFiles
    neutronics.C

\par Documentation
    neutronics.yaml

\*---------------------------------------------------------------------------*/

#ifndef neutronics_H
#define neutronics_H

#include "solver.H"
#include "IOdictionary.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "autoPtr.H"
#include "timeProfile.H"
#include "dynamicFvMesh.H"
#include "liquidFuelTransport.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                          Class neutronics Declaration
\*---------------------------------------------------------------------------*/

class neutronics
:
    public solver,
    public IOdictionary
{
protected:

    // Protected Data

        //- State of the reactor "reactorState" (keff, power and the
        //  solver states), in <time>/uniform; read if present, written.
        //  Registered on Time: one per case
        IOdictionary reactorState_;

        //- Effective multiplication factor [-], reactorState keff
        //  (default 1)
        scalar keff_;

        //- Target power [W], reactorState power (default 1)
        scalar pTarget_;

        //- Total power [W] at the start of the time step: power() at the
        //  first call of the step, before its solve
        //  (storeStepStartPower()); maxDeltaT() compares the power after
        //  the step with it
        scalar pTotOld_;

        //- Time index of the step whose start power pTotOld_ holds (-1
        //  before the first call)
        label pTotOldTimeIndex_;

        //- Fuel power density "powerDensity" [W/m3]; read if present,
        //  written
        volScalarField powerDensity_;

        //- Power density "secondaryPowerDensity" [W/m3] of the structures
        //  with liquid fuel, or of the liquid with solid fuel; read if
        //  present, written
        volScalarField secondaryPowerDensity_;

        //- Fuel power per unit cell volume "cellPowerDensity" [W/m3]:
        //  powerDensity times fuelFraction, for the porous-medium regions
        //  (thermal-hydraulics); read if present, written
        volScalarField cellPowerDensity_;

        //- Secondary power per unit cell volume "secondaryCellPowerDensity"
        //  [W/m3]: secondaryPowerDensity times secondaryPowerVolumeFraction;
        //  read if present, written
        volScalarField secondaryCellPowerDensity_;

        //- One-group flux "oneGroupFlux" [1/m2/s] (spatial solvers: sum of
        //  the group fluxes); read if present, written
        volScalarField oneGroupFlux_;

        //- Fuel temperature "TFuel" [K], mapped from thermal-hydraulics;
        //  read if present, written
        volScalarField TFuel_;

        //- Cladding temperature "TClad" [K], mapped from thermal-hydraulics;
        //  read if present, written
        volScalarField TClad_;

        //- Coolant temperature "TCool" [K], mapped from thermal-hydraulics;
        //  read if present, written
        volScalarField TCool_;

        //- Coolant density "rhoCool" [kg/m3], mapped from
        //  thermal-hydraulics; read if present, written
        volScalarField rhoCool_;

        //- Structure temperature "TStruct" [K], mapped from
        //  thermal-hydraulics, also used for the driveline temperature;
        //  read if present, written
        volScalarField TStruct_;

        //- Structure temperature "TStructMech" [K], mapped from
        //  thermo-mechanics; read if present, written
        volScalarField TStructMech_;

        //- Diffusion coefficient [m] read by the albedoSP3 boundary
        //  condition (diffCoeffName Dalbedo). Diffusion, SP3 and adjoint
        //  set it before each group operator is assembled or solved; point
        //  kinetics creates it only so that flux<g> files with albedoSP3
        //  patches can be read (value 1 m, never updated). Registered, not
        //  read, not written; not created for SN
        autoPtr<volScalarField> DalbedoPtr_;

        //- Other SP3 flux moment [1/m2/s] read by the albedoSP3 boundary
        //  condition, set with Dalbedo by SP3; diffusion, adjoint and point
        //  kinetics never update it (zero for diffusion and adjoint; point
        //  kinetics creates it for the same reason as Dalbedo). Registered,
        //  not read, not written; not created for SN
        autoPtr<volScalarField> fluxStarAlbedoPtr_;

        //- Liquid-fuel fields U, alpha, nut, mu, phi and diffCoeffPrec;
        //  empty for solid fuel. Created by createLiquidFuelTransport()
        autoPtr<neutronicsModels::liquidFuelTransport> liquidFuelTransport_;

        //- Residual [-] of the last call for the coupling loops
        //  (getResidual()): diffusion, SP3, adjoint and SN, the largest
        //  initial residual of the group (SN: direction) solves of all the
        //  iterations of the call; liquid-fuel point kinetics, the largest
        //  initial residual of the precursor equations; 0 for solid-fuel
        //  point kinetics, which does not set it
        scalar residual_;

        //- neutronicsProperties eigenvalueNeutronics (default false):
        //  keff calculation instead of a transient
        const bool eigenvalueNeutronics_;

        //- neutronicsProperties externalSourceNeutronics (default false):
        //  external neutron source (diffusion and point kinetics)
        const bool externalSourceNeutronics_;

        //- neutronicsProperties liquidFuel (default false): precursors
        //  carried by the fuel (e.g. molten-salt reactors)
        const bool liquidFuel_;

        //- Dictionary constant/<region>/externalSource; read if present
        IOdictionary externalSource_;

        //- Modulation factor [-] of the external source in time,
        //  externalSourceModulationTimeProfile of externalSource
        timeProfile externalSourceModulationTimeProfile_;


    // Protected Member Functions

        //- Albedo work field Dalbedo [m]; FatalError if it was not created
        //  (SN)
        volScalarField& Dalbedo()
        {
            return *DalbedoPtr_;
        }

        //- Albedo work field fluxStarAlbedo [1/m2/s]; FatalError if it was
        //  not created (SN)
        volScalarField& fluxStarAlbedo()
        {
            return *fluxStarAlbedoPtr_;
        }

        //- Create the liquid-fuel fields with the read and write options
        //  of the calling solver
        void createLiquidFuelTransport
        (
            const neutronicsModels::liquidFuelTransport::options& opts
        );

        //- Liquid-fuel fields; FatalError if they were not created (solid
        //  fuel)
        neutronicsModels::liquidFuelTransport& liquidFuelFields()
        {
            return *liquidFuelTransport_;
        }

        //- Liquid-fuel fields; FatalError if they were not created (solid
        //  fuel)
        const neutronicsModels::liquidFuelTransport& liquidFuelFields() const
        {
            return *liquidFuelTransport_;
        }

        //- fluidRegionName of nuclearData, else of neutronicsProperties,
        //  else fluidRegion: the fluid region of the liquid-fuel precursor
        //  flux (and of the GEM term of point kinetics); a warning when the
        //  two dictionaries give different names
        static word readFluidRegionName
        (
            const dictionary& nuclearData,
            const dictionary& neutronicsProperties
        );

        //- Warn, once at construction, when dict holds the keyword key,
        //  which no code reads; instead says what to use
        static void warnUnreadKeyword
        (
            const dictionary& dict,
            const word& key,
            const string& instead
        );

        //- Stop with FatalIOError, at construction, when reactorState has
        //  pTarget (the target power is power) or system/controlDict has
        //  liquidFuel (read from neutronicsProperties)
        void checkMovedEntries() const;

        //- Set pTotOld_ to power() at the first call of a time step (a new
        //  time index), before its solve; the later calls of the same
        //  step (coupling loops, FMU iterations) leave it, so that
        //  maxDeltaT() measures the power change over the whole step
        void storeStepStartPower();


public:

    //- Runtime type information
    TypeName("neutronics")


    // Constructors

        //- Construct from mesh. albedoFields: create the work fields
        //  Dalbedo and fluxStarAlbedo of the albedoSP3 boundary condition
        //  before the fields of the derived solvers, so before any field
        //  with albedoSP3 patches is read (false for SN)
        neutronics(dynamicFvMesh& mesh, const bool albedoFields);

        //- No copy construct
        neutronics(const neutronics&) = delete;

        //- No copy assignment
        void operator=(const neutronics&) = delete;


    //- Destructor
    virtual ~neutronics() = default;


    // Member Functions

        //- Neutron flux [1/m2/s] per energy group
        virtual const PtrList<volScalarField>& fluxes() const = 0;

        //- Delayed neutron precursors per precursor group (units of the
        //  solver)
        virtual const PtrList<volScalarField>& precursors() const = 0;

        //- Total power [W]
        virtual scalar power() const = 0;

        //- Maximum time step [s]: maxDeltaT of controlDict, limited so that
        //  the relative power change over a time step (power() against
        //  pTotOld_) stays near maxPowerVariation (default 0.025) and the
        //  step grows by at most 20 %; not limited in eigenvalue mode and
        //  after the first time step of a run (start or restart)
        virtual scalar maxDeltaT() override;

        //- Copy the fields that controlDict removeBaffles and the regionsDict
        //  mappings list into their baffle-less copies; a removeBaffles
        //  dictionary without an entry for this region means false
        virtual void correctBaffleLessFields() override;

        //- Copy the field fieldName of type Type, if it exists on this mesh,
        //  into its copy "<fieldName>.baffleLess" on baffleLessMesh
        template<class Type>
        void correctBaffleLessField
        (
            const word& fieldName,
            fvMesh& baffleLessMesh
        );

        //- Write nothing: required by IOdictionary
        virtual bool writeData(Ostream& os) const override
        {
            return os.good();
        }


    // Access

        //- Effective multiplication factor [-]
        virtual scalar keff() const
        {
            return keff_;
        }

        //- Fuel power density [W/m3]
        const volScalarField& powerDensity() const
        {
            return powerDensity_;
        }

        //- Secondary power density [W/m3]
        const volScalarField& secondaryPowerDensity() const
        {
            return secondaryPowerDensity_;
        }

        //- Fuel power per unit cell volume [W/m3]
        const volScalarField& cellPowerDensity() const
        {
            return cellPowerDensity_;
        }

        //- Secondary power per unit cell volume [W/m3]
        const volScalarField& secondaryCellPowerDensity() const
        {
            return secondaryCellPowerDensity_;
        }

        //- Whether this is a keff calculation (eigenvalueNeutronics)
        bool eigenvalue() const
        {
            return eigenvalueNeutronics_;
        }

        //- Residual [-] of the last call (residual_); 0 for solid-fuel point
        //  kinetics
        virtual scalar getResidual() override
        {
            return residual_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
