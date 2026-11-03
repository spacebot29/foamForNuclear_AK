/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2026 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2606                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2026 OpenCFD Ltd.          |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::solvers::tritiumTransport

Description
    Transport of tritium (or any hydrogen isotope) dissolved in a material,
    solid or liquid. One region holds one material.

    The mobile concentration Cm [1/m3 of medium] obeys

        alpha dCm/dt + div(alpha u Cm)
            = div(alpha D grad Cm + alpha D Q* Cm grad T / (kB T^2))
            - alpha sum_i (dCt_i/dt + lambda Ct_i) - alpha lambda Cm
            + S - q

    - alpha: volume fraction of the cell filled by the medium, 1 minus the
      volumeFraction of the sub-scale structures of the cell (added up
      where they share cells), set once; one in a plain material
    - D = D0 exp(-ED/(kB T)): diffusivity
    - Q*: heat of transport, drives thermal diffusion (Soret effect)
    - Ct_i: concentration held in trap type i (see tritiumTrap)
    - lambda: radioactive decay constant of tritium
    - u: velocity of a flowing medium (liquid metal, purge gas), the
      interstitial one in a porous region, as U of a porous fluid region
    - S: volumetric sources per unit volume of the cell (given field,
      implantation, production)
    - q: uptake per unit volume of the cell by structures too small to be
      meshed, such as the walls of pipes in a coarse flow mesh or the
      pebbles of a pebble bed (see subScaleStructure)

    Concentrations, traps and decay refer to the medium, so inventories are
    integrals of alpha (Cm + Ct); fluxes cross the fraction alpha of a face.
    The field D holds the effective diffusivity alpha D(T), the coefficient seen
    by the boundary conditions, so surfaces, interfaces and closed gas
    volumes stay conservative in a porous region.

    Each time step the trap equations are linearised cell by cell and
    substituted into the mobile equation, which is then solved implicitly;
    this is repeated until Cm stops changing. Tritium is conserved at every
    iteration; the balance of each step is written to
    postProcessing/<region>/<startTime>/tritiumBalance.dat. A time step may
    be solved several times by a coupling loop: every quantity is advanced
    from the old-time fields, so repeating the solve is harmless.

    Temperature comes from the 0/T file, possibly overwritten by a mapping
    from another region. A flowing medium is described by its velocity U
    (0/U file, or mapping from a fluid region). The interpolated face flux
    of alpha U is not exactly divergence-free on this mesh; it is projected,
    as in
    a pressure correction, by solving lap(psi) = div(phi) with psi = 0 on
    the outflow patches and subtracting the flux of grad(psi). The outflow
    patches follow the current flow; walls carry no flux.

    Thermal and turbulent diffusion act inside the region and through
    coupled and fixedValue patches. On the other patches the condition on
    Cm (surface law, interface, zero gradient) sets the whole flux, with D
    alone.

    Material dictionary constant/<region>/tritiumTransportProperties:
    \verbatim
    D0              4.1e-7;     // [m2/s]
    ED              0.39;       // [eV]
    KS0             1.83e24;    // [1/m3/Pa^0.5]
    ES              1.04;       // [eV]
    solubilityLaw   sieverts;   // or henry

    traps
    {
        vacancy
        {
            density         6.3e24;
            k0              8.4e-17;
            Ek              0;
            p0              1.9e13;
            Ep              1.4;
        }
    }

    // Optional
    heatOfTransport 0.39;
    Sct             0.85;
    decay           off;
    implantation
    {
        patch           plasma;
        flux            1e20;
        depth           5e-9;
        width           2e-9;
    }
    productionCrossSection 0.1;
    sourceScale     square;
    subScaleStructures
    {
        hotLeg
        {
            type            radialWall;
            ...
        }
    }
    \endverbatim

    Input fields, zero unless given in 0/ or mapped from another region:
    neutronFlux [1/m2/s] (e.g. mapped from oneGroupFlux of a neutronics
    region), damageRate [dpa/s], tritiumSource [1/m3/s] and nut [m2/s].
    The velocity mapped from a porous fluid region is its interstitial U.

    Advection by the flow of a fluid region (0/U must exist in this region
    to receive the mapping):
    \verbatim
    mappings
    {
        fluidTritium
        {
            fluid
            {
                sourceFields    (T U nut);
                targetFields    (T U nut);
            }
        }
    }
    \endverbatim

    Optional controls in system/<region>/fvSolution (defaults shown; the
    tolerance is on the relative change of Cm):
    \verbatim
    tritiumTransport
    {
        nOuterCorrectors 50;
        tolerance       1e-8;
    }
    \endverbatim

SourceFiles
    tritiumTransport.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef tritiumTransport_H
#define tritiumTransport_H

#include "solver.H"
#include "tritiumTrap.H"
#include "subScaleStructure.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "Function1.H"
#include "OFstream.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                      Class tritiumTransport Declaration
\*---------------------------------------------------------------------------*/

class tritiumTransport
:
    public solver
{
    // Private Data

        //- Material dictionary
        IOdictionary properties_;

        //- Diffusivity pre-exponential factor [m2/s]
        scalar D0_;

        //- Diffusion activation energy [eV]
        scalar ED_;

        //- Heat of transport [eV]; zero without thermal diffusion
        scalar Qstar_;

        //- Decay constant [1/s]
        scalar lambda_;

        //- Temperature [K]
        volScalarField T_;

        //- Mobile concentration [1/m3]
        volScalarField Cm_;

        //- Volume fraction of the cell filled by the medium, 1 minus the
        //  volumeFraction of the sub-scale structures (one elsewhere);
        //  set once, not read, written or mapped
        volScalarField alpha_;

        //- Effective diffusivity alpha*D(T) [m2/s]: the coefficient of
        //  the face fluxes, also seen by the boundary conditions
        volScalarField D_;

        //- Trap types
        PtrList<tritiumTrap> traps_;

        //- Structures too small to be meshed that exchange tritium with
        //  the medium, e.g. the walls of pipes in a coarse flow mesh
        PtrList<subScaleStructure> structures_;

        //- Volumetric source from 0/tritiumSource [1/m3/s]
        volScalarField source_;

        //- Neutron flux [1/m2/s]; zero unless read or mapped from
        //  neutronics
        volScalarField neutronFlux_;

        //- Macroscopic cross section producing tritium [1/m]
        scalar productionXS_;

        //- Time profile multiplying the volumetric sources (tritiumSource
        //  and production), e.g. the burn and dwell of a pulsed plasma;
        //  one when absent
        autoPtr<Function1<scalar>> sourceScale_;

        //- Implanted flux [1/m2/s]
        autoPtr<Function1<scalar>> implantationFlux_;

        //- Implantation profile, integrates to the patch area [1/m]
        scalarField implantationProfile_;

        //- Displacement damage rate [dpa/s]; zero unless read or mapped
        volScalarField damageRate_;

        //- Turbulent viscosity of the flowing medium [m2/s]; zero unless
        //  read or mapped from a fluid region, and zero on walls
        volScalarField nut_;

        //- Turbulent Schmidt number: the turbulent diffusivity is nut/Sct
        scalar Sct_;

        //- Velocity of the medium [m/s], when given in this region (file or
        //  mapping from a fluid region)
        autoPtr<volVectorField> U_;

        //- Potential correcting the flux of U to zero divergence on this
        //  mesh (only with U)
        autoPtr<volScalarField> fluxPotential_;

        //- Maximum number of iterations per time step
        label nOuter_;

        //- Convergence tolerance on the relative change of Cm
        scalar tolerance_;

        //- Initial residual of the first mobile solve of the step
        scalar residual_;

        //- Balance file
        autoPtr<OFstream> balanceFile_;

        //- Balance line of the current time step, written once the step
        //  is over (a coupling loop may solve a step several times)
        string balanceLine_;

        //- Time index of balanceLine_
        label balanceTimeIndex_;


    // Private Member Functions

        //- Read the implantation source
        void readImplantation(const dictionary& dict);

        //- Open the balance file and write its header
        void openBalanceFile();

        //- Update D from T and alpha
        void updateDiffusivity();

        //- Create the flux potential, fixed to zero on the outflow patches
        //  of the flux phiU; rebuilt only when these patches change
        void updateFluxPotential(const surfaceScalarField& phiU);

        //- Face flux of U made divergence-free on this mesh [m3/s]
        tmp<surfaceScalarField> projectedFlux();

        //- Volumetric flux of the flowing medium [m3/s], invalid if none
        tmp<surfaceScalarField> flowFlux();

        //- Molecular plus turbulent diffusivity D + nut/Sct [m2/s]
        tmp<volScalarField> diffusivity() const;

        //- Thermal diffusion written as a face flux [m3/s], invalid if none
        tmp<surfaceScalarField> soretFlux() const;

        //- Total volumetric source [1/m3/s]
        tmp<scalarField> sources() const;

        //- Assemble and solve the mobile equation, return initial residual
        scalar solveMobile
        (
            const scalar rDeltaT,
            const tmp<surfaceScalarField>& phi,
            const scalarField& S
        );

        //- Write the pending balance line to the file
        void flushBalance();

        //- Compute the tritium balance of the time step
        void writeBalance
        (
            const scalar rDeltaT,
            const tmp<surfaceScalarField>& phi,
            const scalarField& S,
            const label nIter
        );


public:

    //- Runtime type information
    TypeName("tritiumTransport");


    // Constructors

        //- Construct from region mesh
        tritiumTransport(dynamicFvMesh& mesh);

        //- No copy construct
        tritiumTransport(const tritiumTransport&) = delete;


    //- Destructor, writes the last balance line
    virtual ~tritiumTransport();


    // Member Functions

        //- Maximum time step: maxDeltaT of controlDict (no stability limit)
        virtual scalar maxDeltaT();

        //- Solve one time step
        virtual void correctPhysics();

        //- Initial residual of the mobile equation
        virtual scalar getResidual();


    // Member Operators

        //- No copy assignment
        void operator=(const tritiumTransport&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
