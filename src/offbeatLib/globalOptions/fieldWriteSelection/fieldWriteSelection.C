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

#include "fieldWriteSelection.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "pointFields.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace Foam
{

// True if obj is a field of one of the primitive types on GeoMesh. Testing
// the DimensionedField base also catches the GeometricFields.
template<class GeoMesh>
static bool isFieldOn(const regIOobject& obj)
{
    return
    (
        isA<DimensionedField<scalar, GeoMesh>>(obj)
     || isA<DimensionedField<vector, GeoMesh>>(obj)
     || isA<DimensionedField<sphericalTensor, GeoMesh>>(obj)
     || isA<DimensionedField<symmTensor, GeoMesh>>(obj)
     || isA<DimensionedField<tensor, GeoMesh>>(obj)
    );
}


// The name of the field whose old-time level this is (T for T_0 and
// T_0_0), or the name itself
static word currentTimeName(const word& name)
{
    word base(name);

    while (base.size() > 2 && base.ends_with("_0"))
    {
        base.resize(base.size() - 2);
    }

    return base;
}

} // End namespace Foam


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::wordRes Foam::fieldWriteSelection::readSelection
(
    const dictionary& dict
)
{
    const entry* eptr = dict.findEntry("writeFields", keyType::LITERAL);

    if (!eptr)
    {
        return wordRes();
    }

    // A word in place of the list: a single name without parentheses, or a
    // switch as the writeFields entry of some function objects
    if
    (
        eptr->isDict()
     || eptr->stream().empty()
     || eptr->stream().front().isWord()
    )
    {
        FatalIOErrorInFunction(dict)
            << "The entry writeFields must be a list of the names of the"
            << " fields to write, e.g." << nl << nl
            << "    writeFields     (T Q);" << nl << nl
            << "Remove the entry to write all the fields." << nl
            << exit(FatalIOError);
    }

    wordRes select(dict.get<wordRes>("writeFields", keyType::LITERAL));

    if (select.empty())
    {
        FatalIOErrorInFunction(dict)
            << "Empty writeFields list: no field of the region would be"
            << " written, and the run could not be restarted." << nl
            << "List the fields to write, e.g. writeFields (T);, or remove"
            << " the entry to write all the fields." << nl
            << exit(FatalIOError);
    }

    return select;
}


bool Foam::fieldWriteSelection::isField(const regIOobject& obj)
{
    return
    (
        isFieldOn<volMesh>(obj)
     || isFieldOn<surfaceMesh>(obj)
     || isFieldOn<pointMesh>(obj)
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fieldWriteSelection::fieldWriteSelection
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    active_(dict.found("writeFields", keyType::LITERAL)),
    select_(readSelection(dict)),
    excluded_()
{
    if (active_)
    {
        Info<< "Region " << mesh_.name() << ": writing only the fields "
            << flatOutput(select_) << " (writeFields)" << nl << endl;
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::label Foam::fieldWriteSelection::apply()
{
    if (!active_)
    {
        return 0;
    }

    label nChanged = 0;
    DynamicList<word> newlyExcluded;

    // The registry stores non-const pointers: the write option of each object
    // can be changed through them
    forAllConstIters(mesh_.thisDb(), iter)
    {
        regIOobject& obj = *iter.val();
        const regIOobject& cobj = obj;

        if
        (
            cobj.writeOpt() != IOobject::NO_WRITE
         && isField(cobj)
         && !select_.match(cobj.name())
         && !select_.match(currentTimeName(cobj.name()))
        )
        {
            obj.writeOpt(IOobject::NO_WRITE);
            ++nChanged;

            if (excluded_.insert(cobj.name()))
            {
                newlyExcluded.push_back(cobj.name());
            }
        }
    }

    if (newlyExcluded.size())
    {
        Foam::sort(newlyExcluded);

        Info<< "Region " << mesh_.name() << ": not writing the fields "
            << flatOutput(newlyExcluded) << " (writeFields)" << nl << endl;
    }

    return nChanged;
}


// ************************************************************************* //
