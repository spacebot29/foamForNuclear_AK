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
    Foam::neutronics

Group
    none

Description
    Base class for neutronic models.
    Reference publications [@FIORINA201524] [@FIORINA201515226].

Usage

    In the neutronicsProperties file, for keff calculation in a critical
    reactor:
    \verbatim
        eigenvalueNeutronics        true;
    \endverbatim

    For a subcritical reactor driven by an external neutron source (only for
    diffusionNeutronics sub-solver):
    \verbatim
        eigenvalueNeutronics        false;
        externalSourceNeutronics    true;
    \endverbatim


\mainauthor of this file (and associated .C or included .H files):
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>, EPFL (Swizerland)

SourceFiles
    neutronics.C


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

    //- Dictionary from which keff, power are read
    IOdictionary reactorState_;

    //- k effective
    scalar keff_;

    //- Target power
    scalar pTarget_;

    //- Old total power
    scalar pTotOld_;

    //- Fuel power density
    volScalarField powerDensity_;

    //- Power density for for powerStructure, in case of liquid
    //  fuel, or for liquid, in case of solid fuel
    volScalarField secondaryPowerDensity_;

    //- One group averaged neutron flux
    volScalarField oneGroupFlux_;

    //- Mapped fuel temperature field from thermal-hydraulics
    volScalarField TFuel_;

    //- Mapped cladding temperature field from thermal-hydraulics
    volScalarField TClad_;

    //- Mapped coolant temperature field from thermal-hydraulics
    volScalarField TCool_;

    //- Mapped coolant density field from thermal-hydraulics
    volScalarField rhoCool_;

    //- This is also used to compute TDriveline
    volScalarField TStruct_;

    //- Mapped structure temprature field from thermal-mechanics
    volScalarField TStructMech_;

    //- Diffusion coefficient [m] read by the albedoSP3 boundary condition
    //  (diffCoeffName Dalbedo). Diffusion, SP3 and adjoint set it before
    //  each group operator is assembled or solved; point kinetics creates
    //  it only so that flux<g> files with albedoSP3 patches can be read
    //  (value 1 m, never updated). Registered, not read, not written; not
    //  created for SN
    autoPtr<volScalarField> DalbedoPtr_;

    //- Other SP3 flux moment [1/m2/s] read by the albedoSP3 boundary
    //  condition (zero for diffusion and adjoint), set with Dalbedo (point
    //  kinetics: created for the same reason as Dalbedo, never updated).
    //  Registered, not read, not written; not created for SN
    autoPtr<volScalarField> fluxStarAlbedoPtr_;

    //- Liquid-fuel fields U, alpha, alphat, mu, phi and diffCoeffPrec;
    //  empty for solid fuel. Created by createLiquidFuelTransport()
    autoPtr<neutronicsModels::liquidFuelTransport> liquidFuelTransport_;

    //- Solver residual
    scalar residual_;

    //- Eigenvalue flag
    const bool eigenvalueNeutronics_;

    //- External source flag
    const bool externalSourceNeutronics_;

    //- Liquid fuel (e.g. true for MSRs)
    const bool liquidFuel_;

    //- maxDeltaT() applies no power-variation limit while the time is not
    //  larger than the deltaT of controlDict (set by diffusionNeutronics)
    bool maxDeltaTFirstStepGuard_;

    //-
    pointField originalPoints_;

    //- External source file
    IOdictionary externalSource_;

    //- Source modulation time profile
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


private:

    //- Disallow default bitwise copy construct
    neutronics(const neutronics&);

    //- Disallow default bitwise assignment
    void operator=(const neutronics&);

public:

    //- Runtime type information
    TypeName("neutronics")

    //- Constructors

        //- Construct from mesh. albedoFields: create the work fields
        //  Dalbedo and fluxStarAlbedo of the albedoSP3 boundary condition
        //  before the fields of the derived solvers, so before any field
        //  with albedoSP3 patches is read (false for SN)
        neutronics(dynamicFvMesh& mesh, const bool albedoFields);

    //- Destructor
        virtual ~neutronics(){}

    //- Member Functions

        //- Return fluxes
        virtual const PtrList<volScalarField>& fluxes() const = 0;

        //- Return precursors
        virtual const PtrList<volScalarField>& precursors() const = 0;

        //- Return power
        virtual scalar power() const = 0;

        //- Maximum time step [s]: maxDeltaT of controlDict, limited so that
        //  the relative power change per time step stays near
        //  maxPowerVariation (default 0.025) and the step grows by at most
        //  20 %
        virtual scalar maxDeltaT() override;

        virtual void correctBaffleLessFields();

        template<class Type>
        void correctBaffleLessField(word fieldName, fvMesh& baffleLessMesh);

        virtual void deformMesh();


        //- Required to remove "abstractedness" from IOdictionary
        virtual bool writeData(Ostream& os) const
        {
            return os.good();
        }


        //- Access

            virtual scalar keff() const
            {
                return keff_;
            }

            const volScalarField& powerDensity() const
            {
                return powerDensity_;
            }

            const volScalarField& secondaryPowerDensity() const
            {
                return secondaryPowerDensity_;
            }

            bool eigenvalue() const
            {
                return eigenvalueNeutronics_;
            }

            virtual scalar getResidual()
            {
                return residual_;
            };
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} //End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
