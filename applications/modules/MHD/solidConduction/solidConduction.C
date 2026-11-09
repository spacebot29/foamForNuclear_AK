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

\*---------------------------------------------------------------------------*/

#include "solidConduction.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(solidConduction, 0);
    addToRunTimeSelectionTable
    (
        solver,
        solidConduction,
        dynamicFvMesh
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::solidConduction::solidConduction
(
    dynamicFvMesh& mesh
)
:
    solver(mesh)
{
    const word& region = mesh.name();

    FatalErrorInFunction
        << "The MHD region solver solidConduction (region " << region
        << ") has been removed." << nl
        << "A conducting wall is now modelled by electricalConduction"
        << " (charge conservation) and, if it is heated or its temperature"
        << " matters, by extendedThermoMechanics (OFFBEAT: heat conduction,"
        << " heat sources, mechanics) in a second region on the same mesh."
        << nl << nl
        << "To convert the case:" << nl
        << "  - isothermal wall: in system/regionsDict select"
        << " electricalConduction for " << region << "; remove 0/" << region
        << "/T, constant/" << region << "/solidProperties and constant/"
        << region << "/fvOptions; rename the sub-dictionary solidConduction"
        << " of system/" << region << "/fvSolution to electricalConduction;"
        << " if sigma depends on T, add uniformT [K] to constant/" << region
        << "/sigmaProperties." << nl
        << "  - heated wall: also add a region on a copy of the wall mesh,"
        << " solved by extendedThermoMechanics: constant/<thermalRegion>/"
        << "thermoMechanicalProperties (materials by cell zone), the"
        << " temperature with 'kappaMethod lookup; kappa k;' on coupled"
        << " patches, and the heating as the field Q [W/m3] (no fvOptions)."
        << " Map the fluid interface patches to the thermal region"
        << " (mappedWall sampleRegion) and give the fluid Pot condition"
        << " (electricallyCoupledMixed) the entries 'sampleRegion " << region
        << "; samplePatch <wall patch>;'. Map T from the thermal region to "
        << region << " (mapMethod mapNearest) only if sigma depends on T."
        << nl << nl
        << "See the MHD user guide, section 'Coupling with solid walls'."
        << exit(FatalError);
}


// ************************************************************************* //
