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

Function
    Foam::neutronicsModels::readReactorStateList

Description
    Read a list entry of reactorState, or return the default if the entry
    is absent.

    The entries of reactorState are text tokens, also when the case is
    written in binary format (the file header then says binary). A list
    with a size prefix, as written by dictionary::set, would then be read
    as raw binary data, which a token stream cannot provide
    (ITstream::readRaw is not implemented): the list is therefore always
    parsed as ASCII. Used by point kinetics for the restart state
    (precursorPowers, powerRecord).

\mainauthor
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA)

SourceFiles
    readReactorStateList.H (header only)

\*---------------------------------------------------------------------------*/

#ifndef readReactorStateList_H
#define readReactorStateList_H

#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

//- The list entry keyword of reactorState parsed as ASCII, or deflt if
//  reactorState has no such entry
template<class ListType>
ListType readReactorStateList
(
    const dictionary& reactorState,
    const word& keyword,
    const ListType& deflt
)
{
    const entry* eptr = reactorState.findEntry(keyword, keyType::LITERAL);

    if (!eptr)
    {
        return deflt;
    }

    ITstream& is = eptr->stream();
    is.format(IOstreamOption::ASCII);

    ListType value(is);
    reactorState.checkITstream(is, keyword);

    return value;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
