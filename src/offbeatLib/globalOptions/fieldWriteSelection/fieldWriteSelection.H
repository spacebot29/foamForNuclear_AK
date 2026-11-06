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
    Foam::fieldWriteSelection

Description
    Opt-in selection of the fields that an OFFBEAT region writes.

    The optional entry writeFields of the OFFBEAT dictionary of the region
    lists the names of the fields to write, regular expressions allowed:
    \verbatim
        writeFields     (T Q "sigma.*");
    \endverbatim
    The dictionary is constant/solverDict for the standalone offbeat solver,
    constant/<region>/solverDict (or, if absent, thermoMechanicalProperties)
    for an extendedThermoMechanics region of GeN-Foam, and
    constant/<region>/solverDict for a fuelBehaviour region.

    Without the entry nothing changes and every field is written as before.
    With it, apply() sets NO_WRITE on every field of the region mesh that is
    set to be written and does not match the list (old-time copies such as
    T_0 follow their field), so that the writes skip it. The region calls
    apply() at the end of each of its solutions, so the fields created after
    start-up are caught before the writes of the time loop. Writes made
    outside that loop are not filtered: the mapped fields written by
    GeN-Foam -initializeMappedFields, and failedMaterial, created by a
    failure model at the first failure and written at once if the model
    stops the run (stopIfFailed).

    The selection only removes fields: a listed field that the solver does
    not write (e.g. rho or Cp without writeMaterialProperties) stays
    unwritten. It concerns the volume, internal, surface and point fields of
    the standard types (scalar, vector, sphericalTensor, symmTensor, tensor)
    registered on the region mesh; the mesh, the uniform data, and the other
    objects are written as before.

    A restart reads its state from the fields of the start time, so they
    must be in the list: e.g. T, and Q with heatSource constant, for a
    thermal wall; the yaml file lists the state fields of the mechanics and
    of the material models.

    An empty list, or a value that is not a list, stops the run with a
    FatalIOError.

\mainauthor
    C. Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA)

SourceFiles
    fieldWriteSelection.C

\*---------------------------------------------------------------------------*/

#ifndef fieldWriteSelection_H
#define fieldWriteSelection_H

#include "fvMesh.H"
#include "wordRes.H"
#include "HashSet.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class fieldWriteSelection Declaration
\*---------------------------------------------------------------------------*/

class fieldWriteSelection
{
    // Private Data

        //- The region mesh, whose registry holds the fields
        const fvMesh& mesh_;

        //- True if the dictionary has the writeFields entry
        const bool active_;

        //- Names of the fields to write (literal or regular expressions)
        const wordRes select_;

        //- Names of the fields set to NO_WRITE so far, for the log
        wordHashSet excluded_;


    // Private Member Functions

        //- Read and check the writeFields entry of dict: a non-empty list.
        //  Empty if the entry is absent.
        static wordRes readSelection(const dictionary& dict);

        //- True if the object is a volume, internal, surface or point field
        //  of one of the standard primitive types
        static bool isField(const regIOobject& obj);

        //- No copy construct
        fieldWriteSelection(const fieldWriteSelection&) = delete;

        //- No copy assignment
        void operator=(const fieldWriteSelection&) = delete;


public:

    // Constructors

        //- Construct from the region mesh and its OFFBEAT dictionary
        fieldWriteSelection(const fvMesh& mesh, const dictionary& dict);


    // Member Functions

        //- True if the writeFields entry is given
        bool active() const noexcept
        {
            return active_;
        }

        //- The names of the fields to write
        const wordRes& select() const noexcept
        {
            return select_;
        }

        //- Set NO_WRITE on the fields of the region that are set to be
        //  written and do not match the selection; nothing if inactive.
        //  Return the number of fields changed by this call.
        label apply();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
