/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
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
    Foam::solvers::onePhaseMHD

Description
    Region solver for the inductionless magnetohydrodynamic (MHD) flow of a
    liquid metal in an imposed, static magnetic field B0: low magnetic
    Reynolds number, buoyancy, Joule heating.

    The flow is solved by a PIMPLE algorithm in the p_rgh formulation of
    buoyantPimpleFoam, with any fluidThermo model. The electric potential
    Pot follows from charge conservation,
    $$
        \nabla\cdot\left(\sigma_f \nabla\phi\right)
      = \nabla\cdot\left(\sigma_f\,(\mathbf{U}\times\mathbf{B}_0)_f\right)
    $$
    and the current density on the faces is taken from the flux of this
    equation, so that it is conservative (Ni et al. 2007). The Lorentz force
    J x B0 is reconstructed in the cells from the face currents (Siriano et
    al. 2024, eq. (5)) and enters the momentum equation explicitly. For
    stability, sigma |B0|^2 U is added implicitly and subtracted explicitly:
    an isotropic term that cancels at convergence. The Joule heating
    |J|^2/sigma enters the energy equation. The electrical conductivity
    sigma(T) is given by sigmaModel.

    The walls are electrically insulating (zeroGradient potential),
    perfectly conducting (fixedValue), thin conducting walls
    (thinConductiveWall), Hartmann walls with an unresolved Hartmann layer
    (integralHartmann), or conducting solid regions solved by
    electricalConduction (electricallyCoupledMixed).

    References:
    \verbatim
        I. Morozov, Magnetohydrodynamic solver development for liquid metal
        fusion blanket simulation in foamForNuclear, MSc thesis, ETH Zürich,
        2026.
        M.-J. Ni, R. Munipalli, P. Huang, N.B. Morley, M.A. Abdou, A current
        density conservative scheme for incompressible MHD flows at a low
        magnetic Reynolds number. Part II: On an arbitrary collocated mesh,
        J. Comput. Phys. 227 (2007) 205-228,
        https://doi.org/10.1016/j.jcp.2007.07.023
        S. Siriano, L. Melchiorri, S. Pignatiello, A. Tassone, A multi-region
        and a multiphase MHD OpenFOAM solver for fusion reactor analysis,
        Fusion Eng. Des. 200 (2024) 114216,
        https://doi.org/10.1016/j.fusengdes.2024.114216
    \endverbatim

Usage
    Selected in system/regionsDict as <region> onePhaseMHD. Besides the
    standard PIMPLE controls, system/<region>/fvSolution takes:
    \verbatim
    PIMPLE
    {
        solveEnergy     false;  // solve the energy equation (default false)
    }

    onePhaseMHD                 // optional
    {
        // Reference level of the potential: needed, and then mandatory,
        // only if no boundary condition of Pot fixes its value
        PotRefCell      0;      // or PotRefPoint (x y z)
        PotRefValue     0;      // [V]

        tightPotentialCoupling      false;  // default false
        allowThinWallCorners        false;  // default false
        nonOrthCurrentRelaxation    0.5;    // default: see below
    }
    \endverbatim
    - tightPotentialCoupling: also solve the potential in the further sweeps
      of a region-coupling loop (picardLoopNoFluid) and add its residual to
      the coupling residuals. With Pot patches that relax their neighbour
      potential (electricallyCoupledMixed with relaxation), the residual
      given to picardLoopNoFluid is the larger of that residual and the
      coupling residuals of these patches;
    - allowThinWallCorners: run although a cell has current-carrying
      thin-wall conditions on two faces (the run stops otherwise);
    - nonOrthCurrentRelaxation: under-relaxation of the cell current in the
      non-orthogonal correction of the face current, in (0, 1]; default
      min(0.5, cos^2) of the largest non-orthogonality of the mesh.

SourceFiles
    onePhaseMHD.C

\mainauthor
    Igor Morozov <igor.morozov@epfl.ch; igoryau@gmail.com>, EPFL (Switzerland);
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland)

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA), 2026:
    the conservative face current, the non-orthogonal current correction,
    the iteration of the coupling with wall regions (tightPotentialCoupling,
    the coupling residual), the magnetic time-step limit, the thin-wall
    corner check, the optional dictionary, and fixes

\*---------------------------------------------------------------------------*/

#ifndef onePhaseMHD_H
#define onePhaseMHD_H

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "fluidThermo.H"
#include "turbulentFluidThermoModel.H"
#include "bound.H"
#include "pimpleControl.H"
#include "pressureControl.H"
#include "fvOptions.H"
#include "sigmaModel.H"
#include "solver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                      Class onePhaseMHD Declaration
\*---------------------------------------------------------------------------*/

class onePhaseMHD
:
    public solver
{
    // Private Data

        //- Mesh of the region
        fvMesh& mesh_;

        //- PIMPLE controls (fvSolution/PIMPLE)
        pimpleControl pimple_;

        //- Thermophysical model of the fluid
        autoPtr<fluidThermo> pThermo_;

        //- Reference to the thermophysical model
        fluidThermo& thermo_;

        //- Density, from the continuity equation and the thermophysical
        //  model
        volScalarField rho_;

        //- Reference to the thermo pressure (a copy would never be updated)
        volScalarField& p_;

        //- Pressure without the hydrostatic part, p - rho*gh
        volScalarField p_rgh_;

        //- Velocity
        volVectorField U_;

        //- Mass flux
        surfaceScalarField phi_;

        //- Pressure limits (pMin, pMax, ... of fvSolution/PIMPLE)
        pressureControl pressureControl_;

        //- Turbulence model (normally laminar)
        autoPtr<compressible::turbulenceModel> turbulence_;

        //- Initial mass, which sets the pressure level of a closed
        //  compressible domain
        dimensionedScalar initialMass_;

        //- Gravitational acceleration (constant/<region>/g)
        uniformDimensionedVectorField g_;

        //- Reference height (constant/<region>/hRef, default 0)
        uniformDimensionedScalarField hRef_;

        //- g & C + |g| hRef in the cells
        volScalarField gh_;

        //- g & Cf + |g| hRef on the faces
        surfaceScalarField ghf_;

        //- Pressure reference cell, used if p_rgh needs a reference
        label pRefCell_;

        //- Pressure in the reference cell [Pa]
        scalar pRefValue_;

        //- Rate of change of the pressure, for the enthalpy equation
        volScalarField dpdt_;

        //- Kinetic energy per unit mass, |U|^2/2
        volScalarField K_;

        //- Finite-volume sources and constraints (fvOptions)
        fv::options& fvOptions_;

        //- Reference to the thermo temperature
        volScalarField& T_;

        //- Upper density limit (fvSolution/PIMPLE rhoMax, default GREAT)
        dimensionedScalar rhoMax_;

        //- Lower density limit (fvSolution/PIMPLE rhoMin, default 0)
        dimensionedScalar rhoMin_;

        //- Multiple reference frames (constant/<region>/MRFProperties)
        IOMRFZoneList MRF_;

        //- Electric potential [V]
        volScalarField Pot_;

        //- Potential reference cell, used if Pot needs a reference
        label PotRefCell_;

        //- Potential in the reference cell [V]
        scalar PotRefValue_;

        //- Current density normal to the faces [A/m2], from the flux of the
        //  potential equation
        surfaceScalarField Jn_;

        //- Current density in the cells [A/m2], reconstructed from Jn_
        volVectorField Jc_;

        //- Cell current reconstructed from the face currents and
        //  under-relaxed: the current in the non-orthogonal correction of
        //  PotEqn.H (read on restart; delete it after a mesh change)
        volVectorField JnonOrth_;

        //- Default under-relaxation of JnonOrth_: min(0.5, cos^2) of the
        //  largest non-orthogonality of the mesh
        scalar JnonOrthRelaxDefault_;

        //- Divergence of the face currents [A/m3], a check of charge
        //  conservation
        volScalarField divJ_;

        //- Lorentz force density J x B0 [N/m3], reconstructed in the cells
        volVectorField lorentz_;

        //- Imposed magnetic field [T], read once
        volVectorField B0_;

        //- Gradient of the potential, read by the thin-wall conditions
        volVectorField gradPot_;

        //- U x B0 on the faces, read by the potential equation and the
        //  thin-wall conditions
        surfaceVectorField UxBf_;

        //- Face interpolate of the Laplacian of the potential, read by the
        //  thin-wall conditions
        surfaceScalarField surfLap_;

        //- Electrical conductivity model sigma(T)
        autoPtr<Foam::sigmaModel> pSigmaModel_;

        //- Electrical conductivity [S/m]: a copy of the field of
        //  pSigmaModel_, refreshed after each update of the model. The
        //  assignment also resets the neighbour values that cyclicAMI
        //  patches cache when their AMI is distributed over processors;
        //  interpolating the field of the model would keep stale ones
        volScalarField sigma_;

        //- Largest initial residual of the pressure and energy equations
        //  since the last call of correctPhysics()
        scalar residual_;

        //- Largest initial residual of the energy equation in the current
        //  call
        scalar energyResidual_;

        //- Largest initial residual of the potential equation in the
        //  current sweep of the region loop
        scalar potResidual_;

        //- Also solve the potential in the tightly coupled sweeps of the
        //  region loop and add its residual to the coupling residuals
        //  (fvSolution: onePhaseMHD { tightPotentialCoupling true; })
        bool tightPotentialCoupling_;

        //- Cumulative global continuity error
        scalar cumulativeContErr_;

        //- True once the warning that a relaxed coupled patch did not see a
        //  new neighbour solve in a tightly coupled sweep is printed
        bool warnedNoNbrSolve_;

        //- Empty directions of the mesh (1 for an empty direction, 0
        //  otherwise): no velocity is solved and no current flows along them
        vector emptyDirections_;

        //- Checks of checkEmptyDirections() that have not warned yet: the
        //  velocity, and U x B0, along an empty direction
        bool checkEmptyU_;
        bool checkEmptyUxB_;


    // Private Member Functions

        //- The onePhaseMHD dictionary of fvSolution, or an empty dictionary
        //  if there is none: all its entries are optional
        dictionary MHDControls() const;

        //- Stop if a cell has current-carrying thin-wall Pot conditions on
        //  two or more faces, unless allowThinWallCorners is set; warn if one
        //  shares its cell with a fixed-value or coupled Pot face
        void checkThinWallCorners() const;

        //- On a 2-D mesh, warn once each if the velocity, or U x B0, has a
        //  part along the empty direction larger than 1 % of its largest
        //  value: OpenFOAM does not solve the velocity along an empty
        //  direction, and no current flows along it, so that part of U x B0
        //  gives no Lorentz force
        void checkEmptyDirections();

        //- Treatment of the non-orthogonal correction of the potential
        //  Laplacian
        enum class potNonOrthCorrection
        {
            none,       //!< no correction (uncorrected, orthogonal, limited 0)
            current,    //!< corrected or limited: built from the current
            scheme      //!< other corrected schemes: their own correction
        };

        //- Treatment of the non-orthogonal correction of the potential
        //  Laplacian with the given scheme name; limitCoeff returns 1 for a
        //  corrected snGrad scheme and psi for a limited one
        potNonOrthCorrection potNonOrthScheme
        (
            const word& laplacianName,
            scalar& limitCoeff
        ) const;

        //- Replace the non-orthogonal correction of the potential Laplacian
        //  (Gauss gradient of Pot) by the one built from the cell current
        void currentNonOrthCorrection
        (
            fvScalarMatrix& PotLaplacian,
            const surfaceScalarField& sigmaf,
            const scalar limitCoeff
        ) const;

        //- Under-relaxed update of JnonOrth_ from the face current flux of a
        //  potential solve
        void updateJnonOrth(const surfaceScalarField& Jflux);

        //- Potential residual of a tightly coupled region loop: the
        //  initial residual of the potential solve, or, if larger, the
        //  largest coupling residual of the Pot patches that relax their
        //  neighbour potential (electricallyCoupledMixed with relaxation)
        scalar potCouplingResidual() const;

        //- Start a new relaxation sequence in the Pot patches that relax
        //  their neighbour potential
        void restartPotRelaxation();

        //- Numbers of updates of the Pot patches that relax their neighbour
        //  potential (-1 for the other patches)
        labelList potRelaxationUpdates() const;


public:

    //- Runtime type information
    TypeName("onePhaseMHD");


    // Constructors

        //- Construct from the mesh of the region
        onePhaseMHD(dynamicFvMesh& mesh);


    //- Destructor
    virtual ~onePhaseMHD(){}


    // Member Functions

        //- Solve a time step: in each outer iteration of the PIMPLE loop,
        //  the potential and the current, the flow and, with solveEnergy,
        //  the energy equation
        virtual void correctPhysics();

        //- Further sweep of a region-coupling loop (picardLoopNoFluid): the
        //  potential and the current with tightPotentialCoupling, then the
        //  energy equation with solveEnergy; the flow is not solved
        virtual void correctTightlyCoupledPhysics();

        //- Time-step limit (used with adjustTimeStep): Courant number
        //  (maxCo, maxDeltaT) and optionally the magnetic damping number
        //  (maxMagneticDampingNumber)
        virtual scalar maxDeltaT();

        //- Solve the energy equation, with Joule heating, then update the
        //  thermophysical model and sigma(T)
        void correctEnergy();

        //- Solve the momentum predictor (if momentumPredictor) and the
        //  pressure correctors
        void correctFluidMechanics();

        //- Solve the potential equation and update the current density
        void correctElectrodynamics();

        //- Print the continuity errors of the time step
        void printContErr();

        //- Residual for the region-coupling loops: the largest initial
        //  residual of the pressure and energy equations, and with
        //  tightPotentialCoupling also of the potential equation
        virtual scalar getResidual()
        {
            return
                tightPotentialCoupling_
              ? max(residual_, potResidual_)
              : residual_;
        }

        //- Thermal residual for the region-coupling loops: the largest
        //  initial residual of the energy equation, and with
        //  tightPotentialCoupling also the potential residual
        //  (potCouplingResidual(); picardLoopNoFluid)
        virtual scalar getThermalResidual()
        {
            return
                tightPotentialCoupling_
              ? max(energyResidual_, potCouplingResidual())
              : energyResidual_;
        }

        //- Nothing to do: the region has no baffles
        virtual void correctBaffleLessFields();

        //- Nothing to do: the mesh is static
        virtual void deformMesh();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
