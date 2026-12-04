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
    Foam::neutronicsModels::liquidFuelPointKinetics

Description
    Delayed neutron precursors of the pointKinetics solver with a liquid
    fuel: the precursors are carried by the fuel, so the precursor powers
    of the point-kinetics equations come from transport equations for the
    precursor power per fuel volume \f$c_k\f$ (precPKStar<k>, W/m3),

    \f[
        \frac{\partial (\alpha c_k)}{\partial t} + \lambda_k \alpha c_k
          + \nabla \cdot (\phi c_k) - c_k \left(\frac{\partial \alpha}
            {\partial t} + \nabla \cdot \phi\right)
          - \nabla \cdot (\alpha D \nabla c_k)
          = m \, \hat{\varphi} \, \frac{\beta_k P_f}{\Lambda}
    \f]

    assembled by precursorTransportEqn(), with the fuel volume fraction
    \f$\alpha\f$, the face flux \f$\phi\f$ and the diffusivity \f$D\f$ of
    liquidFuelTransport, the mask \f$m\f$ of the fuel zones (fuelZones of
    nuclearData) and the flux shape \f$\hat{\varphi}\f$ (initOneGroupFlux
    normalised to a unit integral). The precursor powers are the averages
    of \f$\alpha c_k\f$ (precPK<k>) weighted by \f$\hat{\varphi}\f$ over
    the fuel zones, and the delayed neutron fraction with the recirculation
    is \f$\beta_{LF} = \sum_k \hat{C}_k \lambda_k \Lambda / P_f^n\f$.

    At the first solve of a run, with initPrecursorsLiquidFuel, the
    precursors are first brought to their equilibrium (once: the other
    solves of the first time step in a coupling loop do not repeat it):
    pseudo time stepping per group (pseudoTimeSteps, pseudoTimeStepSize,
    pseudoTimeRelaxation of nuclearData, or their List variants), or one
    steady solve when no group has pseudo time steps. The transient
    equations and the fission power are then iterated until the largest
    initial residual of the precursor equations is below
    neutronIterationResidual, or maxNeutronIterations iterations are done
    (with a warning); the largest initial residual of the iterations is
    the residual of the solver in the coupling loops.

    The face flux is the alphaPhi of the fluid region (fluidRegionName of
    nuclearData, else of neutronicsProperties), copied face by face, when
    the fluid mesh is identical to this mesh on every processor (cells,
    faces, patches, cell centres), else the flux of U alpha; the choice is
    made at the first solve (selectFluxPath()). A patch empty in one
    region only gets no fuel flux in the copy.

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the code was moved

\contribution
    Brenton Holladay <brent10@tamu.edu>, Texas A&M University (USA):
    conservative precursor flux copied from the fluid alphaPhi, continuity
    correction of the liquid-fuel precursor equations, flux weight
    normalised over the fuel zones, pseudo time stepping of the
    liquid-fuel precursor initialisation;
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    class for the liquid-fuel precursors of point kinetics

SourceFiles
    liquidFuelPointKinetics.C

\par Documentation
    liquidFuelPointKinetics.yaml

\*---------------------------------------------------------------------------*/

#ifndef liquidFuelPointKinetics_H
#define liquidFuelPointKinetics_H

#include "volFields.H"
#include "PtrList.H"
#include "liquidFuelTransport.H"
#include "prkeIntegrator.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                   Class liquidFuelPointKinetics Declaration
\*---------------------------------------------------------------------------*/

class liquidFuelPointKinetics
{
    // Private Data

        //- Mesh of the neutronics region
        const fvMesh& mesh_;

        //- Fluid region whose alphaPhi gives the precursor face flux
        //  (fluidRegionName of nuclearData, else of neutronicsProperties,
        //  default fluidRegion)
        const word fluidRegionName_;

        //- Schmidt number [-] (neutronicsProperties ScNo, default 1)
        const scalar ScNo_;

        //- Flag to initialize the concentration of precursors to their
        //  equilibrium value at the beginning of the simulation
        //  (neutronicsProperties initPrecursorsLiquidFuel, default false)
        const bool initPrecursors_;

        //- Pseudo time steps of the precursor initialisation, per delayed
        //  group. Use per-precursor pseudo time stepping to improve
        //  numerical stability when initializing the precursor
        //  distribution
        labelList pseudoTimeSteps_;

        //- Pseudo time step size per delayed group [s]
        scalarList pseudoTimeStepSizes_;

        //- Relaxation factor of the pseudo time steps per delayed group [-]
        scalarList pseudoTimeRelaxations_;

        //- True once initialise() has brought the precursors to their
        //  equilibrium in this run
        bool initialised_;

        //- True once solveTransient() has warned that the iterations
        //  stopped at maxNeutronIterations
        bool iterationLimitWarned_;

        //- True once selectFluxPath() has chosen the precursor face flux
        bool fluxPathSelected_;

        //- True when the precursor face flux is the fluid alphaPhi, copied
        //  face by face (identical meshes on every processor)
        bool copyAlphaPhi_;

        //- Cells of the fuel zones (fuelZones; all cells without zones),
        //  where the precursors are produced: "pointKinetics.isFuel_" [-],
        //  not read, not written
        volScalarField isFuel_;

        //- Flux shape of the precursor source "initOneGroupFlux"
        //  [1/m2/s], part of the restart state: read if present, written
        volScalarField initOneGroupFlux_;

        //- Normalised flux shape "initOneGroupFluxN" [1/m3]: not read, not
        //  written
        volScalarField initOneGroupFluxN_;

        //- Integral over the fuel zones of the square of the normalised
        //  flux shape [1/m3]
        scalar domainIntegratedInitOneGroupFluxN_;

        //- Precursor powers per total volume "precPK<k>" = alpha
        //  precPKStar<k> [W/m3]: read if present, written
        PtrList<volScalarField> precPK_;

        //- Precursor powers per fuel volume "precPKStar<k>" [W/m3], solved:
        //  read if present, written
        PtrList<volScalarField> precPKStar_;

        //- Precursor powers weighted by the flux shape [W]
        scalarList weightedPrecursors_;

        //- Estimated delayed neutron fraction including the recirculation
        //  of the precursors [-]
        scalar beta_;


    // Private Member Functions

        //- Shape [1/m3] of the precursor sources, the same for all groups:
        //  the fuel cells times the normalised flux shape
        tmp<volScalarField> sourceShape() const;

        //- Source of the precursor equation of group precI [W/m3/s]: the
        //  source shape [1/m3] times beta_k P_f/Lambda
        tmp<volScalarField> precursorSource
        (
            const volScalarField& shape,
            const label precI,
            const prkeIntegrator& prke
        ) const;

        //- Diffusivity [m2/s] of the precursor equations on the faces,
        //  the same for all groups: interpolate(alpha)*interpolate(D)
        static tmp<surfaceScalarField> faceDiffusivity
        (
            const liquidFuelTransport& transport
        );

        //- Precursor power of group precI weighted by the flux shape [W]
        scalar weightedPrecursor(const label precI) const;

        //- Difference between fluidMesh and this mesh on this processor,
        //  empty when they are identical: the same cells, internal faces
        //  with the same owner and neighbour, boundary patches with the
        //  same names and face cells (of any types), and cell centres
        //  within 1e-6 of the cube root of the cell volume
        string meshDifference(const fvMesh& fluidMesh) const;

        //- Choose, once per run and the same on every processor, the
        //  precursor face flux: the fluid alphaPhi when the fluid region
        //  has it and its mesh is identical to this mesh on every
        //  processor, else the flux of U*alpha; log the choice and the
        //  patches empty in one region only
        void selectFluxPath();

        //- Update the precursor face flux phi of the liquid-fuel fields:
        //  the fluid alphaPhi copied face by face (zero on the patches
        //  empty in one region only), or the flux of U*alpha
        //  (selectFluxPath())
        void updatePrecursorFlux(liquidFuelTransport& transport);


public:

    // Constructors

        //- Construct from the mesh, nuclearData, neutronicsProperties, the
        //  fluid region of the precursor flux, the one-group flux (initial
        //  flux shape), the precursor field template defaultPrec and the
        //  number of delayed groups; prints the liquid-fuel options
        liquidFuelPointKinetics
        (
            const fvMesh& mesh,
            const dictionary& nuclearData,
            const dictionary& neutronicsProperties,
            const word& fluidRegionName,
            const volScalarField& oneGroupFlux,
            const volScalarField& defaultPrec,
            const label nDelayedGroups
        );

        //- No copy construct
        liquidFuelPointKinetics(const liquidFuelPointKinetics&) = delete;

        //- No copy assignment
        void operator=(const liquidFuelPointKinetics&) = delete;


    //- Destructor
    ~liquidFuelPointKinetics() = default;


    // Member Functions

        //- Set the flux shape of the precursor source to oneGroupFlux and
        //  update the quantities derived from it
        void setInitOneGroupFlux(const volScalarField& oneGroupFlux);

        //- Update the quantities derived from initOneGroupFlux: its
        //  normalised shape and the fuel-weighted integral of its square
        void normaliseInitOneGroupFlux();

        //- Precursor diffusivity, with the coolant density rhoCool
        //  [kg/m3], and precursor face flux of transport
        void updateTransport
        (
            liquidFuelTransport& transport,
            const volScalarField& rhoCool
        );

        //- Equilibrium precursors at the fission power of prke: pseudo
        //  time stepping, or one steady solve when no group has pseudo
        //  time steps; marks the precursors as initialised
        void initialise
        (
            const liquidFuelTransport& transport,
            const prkeIntegrator& prke
        );

        //- precPK<k> = alpha precPKStar<k>, the weighted precursor powers
        //  and the delayed neutron fraction with recirculation
        void correctBeta
        (
            const volScalarField& alpha,
            const prkeIntegrator& prke
        );

        //- Transient precursor equations over the time step dt [s] and
        //  the fission power of prke at the reactivity rho [-], with the
        //  subcritical index zeta [-] and the external source power of
        //  the time step source [W], iterated until the largest initial
        //  residual of the precursor equations is at most residual or
        //  maxIterations iterations are done (a warning the first time the
        //  limit stops them, one log line at each later call that reaches
        //  it, so at each sweep of a coupling loop). Returns the largest
        //  initial residual of the precursor equations over the iterations
        scalar solveTransient
        (
            const liquidFuelTransport& transport,
            prkeIntegrator& prke,
            const scalar dt,
            const scalar rho,
            const scalar zeta,
            const scalar source,
            const scalar residual,
            const label maxIterations
        );


    // Access

        //- True with initPrecursorsLiquidFuel
        bool initPrecursors() const noexcept
        {
            return initPrecursors_;
        }

        //- True once initialise() has run in this run
        bool initialised() const noexcept
        {
            return initialised_;
        }

        //- Delayed neutron fraction with the recirculation of the
        //  precursors [-]
        scalar beta() const noexcept
        {
            return beta_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
