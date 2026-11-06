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
    Foam::solvers::solidConduction

Description
    Removed MHD region solver, kept so that old inputs stop with the
    migration recipe instead of "Unknown solver".

    The former solidConduction solved heat and electric conduction in one
    wall region. A wall is now modelled by electricalConduction (charge
    conservation) and, if it is heated or its temperature matters, by
    extendedThermoMechanics (OFFBEAT: heat conduction, heat sources,
    mechanics) in a second region on the same mesh. Selecting
    solidConduction in system/regionsDict stops the run at construction
    with a message that explains how to convert the case.

    Not to be confused with OFFBEAT's thermal solver solidConduction
    (thermalSolver in thermoMechanicalProperties), which belongs to another
    run-time selection table and is unaffected.

    Reference (the former solver): I. Morozov, Magnetohydrodynamic solver
    development for liquid metal fusion blanket simulation in
    foamForNuclear, MSc thesis, ETH Zürich, 2026.

SourceFiles
    solidConduction.C

\mainauthor
    Igor Morozov <igor.morozov@epfl.ch; igoryau@gmail.com>, EPFL (Switzerland),
    and Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland): the former
    solver;
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA): this
    stub

\*---------------------------------------------------------------------------*/

#ifndef solidConduction_H
#define solidConduction_H

#include "solver.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{

/*---------------------------------------------------------------------------*\
                       Class solidConduction Declaration
\*---------------------------------------------------------------------------*/

class solidConduction
:
    public solver
{
public:

    //- Runtime type information
    TypeName("solidConduction");


    // Constructors

        //- Construct from mesh: stops with the migration recipe
        solidConduction(dynamicFvMesh& mesh);


    //- Destructor
    virtual ~solidConduction() = default;


    // Member Functions (never reached)

        //- No time-step limit
        virtual scalar maxDeltaT()
        {
            return GREAT;
        }

        //- Nothing to solve
        virtual void correctPhysics()
        {}

        //- No residual
        virtual scalar getResidual()
        {
            return 0;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solvers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
