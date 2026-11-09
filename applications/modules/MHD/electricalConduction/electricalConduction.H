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
    Foam::solvers::electricalConduction

Description
    Charge conservation in an electrically conducting solid region, e.g. the
    wall of a liquid-metal duct, coupled to a onePhaseMHD region through
    electricallyCoupledMixed conditions on the potential:
    \verbatim
        laplacian(sigma, Pot) = 0
    \endverbatim
    sigma(T) is given by constant/<region>/sigmaProperties (sigmaModel).

    The temperature is the field T of the region. If <time>/<region>/T
    exists it is read; it is meant to be mapped from a thermal region with
    the same mesh (e.g. extendedThermoMechanics) through the mappings of
    regionsDict, and sigma is updated from it before each potential solve.
    Without the file, T is uniform: the entry uniformT of sigmaProperties,
    mandatory if sigma depends on T.

    Optional output fields, updated after each potential solve so that they
    can be mapped back to other regions (entries of sigmaProperties):
    \verbatim
        jouleHeating    true;   // jouleHeating = |J|^2/sigma [W/m3]
        lorentzForce    true;   // lorentzForce = J x B0 [N/m3], reads B0
    \endverbatim
    Either also writes the current density J [A/m2], reconstructed from the
    face currents of the potential equation.

    Numerical settings in system/<region>/fvSolution:
    \verbatim
        electricalConduction
        {
            // Also solve the potential in the tightly coupled sweeps of the
            // region loop; its residual then counts in the loop residual
            tightPotentialCoupling  false;
            // Needed, and then mandatory, only if no boundary condition of
            // Pot fixes its value (an isolated wall)
            PotRefCell      0;      // or PotRefPoint (x y z)
            PotRefValue     0;
        }
    \endverbatim
    The dictionary itself is optional.

    The residual of the region is the initial residual of the potential
    solve of its last call, zero if the call did not solve the potential.
    The region adds no thermal residual to the loop unless
    tightPotentialCoupling is set.

    The class is the electrical part of the former MHD region solver
    solidConduction (heat and electric conduction in a wall); the heat
    conduction of walls is solved by extendedThermoMechanics.

    Reference: I. Morozov, Magnetohydrodynamic solver development for liquid
    metal fusion blanket simulation in foamForNuclear, MSc thesis, ETH Zürich,
    2026.

SourceFiles
    electricalConduction.C

\mainauthor
    Igor Morozov <igor.morozov@epfl.ch; igoryau@gmail.com>, EPFL (Switzerland),
    and Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland): the MHD
    solidConduction solver, which this solver reduces to its electrical part;
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA): this
    solver

\*---------------------------------------------------------------------------*/

#ifndef electricalConduction_H
#define electricalConduction_H

#include "solver.H"
#include "volFields.H"
#include "fvMatrices.H"
#include "autoPtr.H"
#include "sigmaModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                    Class electricalConduction Declaration
\*---------------------------------------------------------------------------*/

class electricalConduction
:
    public solver
{
    // Private Data

        //- Electrical conductivity sigma(T), registered as "sigma" for the
        //  electricallyCoupledMixed conditions
        autoPtr<Foam::sigmaModel> sigmaModel_;

        //- Temperature [K]: read, mapped from a thermal region, or uniform
        volScalarField T_;

        //- Electric potential [V]
        volScalarField Pot_;

        //- Settings: fvSolution sub-dictionary electricalConduction
        const dictionary controls_;

        //- Also solve the potential in the tightly coupled sweeps
        const bool tightPotentialCoupling_;

        //- Reference cell, if no boundary fixes the level of Pot
        label PotRefCell_;

        //- Potential in the reference cell [V]
        scalar PotRefValue_;

        //- Initial residual of the potential solve of the last call, zero
        //  if the call did not solve the potential
        scalar residual_;

        //- Current density [A/m2], if an output field needs it
        autoPtr<volVectorField> J_;

        //- Joule heating |J|^2/sigma [W/m3], optional
        autoPtr<volScalarField> jouleHeating_;

        //- Imposed magnetic field [T], read if the Lorentz force is wanted
        autoPtr<volVectorField> B0_;

        //- Lorentz force density J x B0 [N/m3], optional
        autoPtr<volVectorField> lorentzForce_;


    // Private Member Functions

        //- Read the uniform temperature of sigmaProperties, checking that
        //  it is given when T is not read and sigma depends on T
        scalar uniformT(const fvMesh& mesh) const;

        //- Update sigma(T), solve the potential and update the outputs
        void solvePotential();

        //- No copy construct
        electricalConduction(const electricalConduction&) = delete;

        //- No copy assignment
        void operator=(const electricalConduction&) = delete;


public:

    //- Runtime type information
    TypeName("electricalConduction");


    // Constructors

        //- Construct from mesh
        electricalConduction(dynamicFvMesh& mesh);


    //- Destructor
    virtual ~electricalConduction() = default;


    // Member Functions

        //- Solve the potential
        virtual void correctPhysics();

        //- Solve the potential again if tightPotentialCoupling is set
        virtual void correctTightlyCoupledPhysics();

        //- No time-step limit
        virtual scalar maxDeltaT()
        {
            return GREAT;
        }

        //- Initial residual of the potential solve of the last call
        virtual scalar getResidual()
        {
            return residual_;
        }

        //- The potential residual if tightPotentialCoupling is set, else
        //  zero: the region has no thermal equation
        virtual scalar getThermalResidual()
        {
            return tightPotentialCoupling_ ? residual_ : 0;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
