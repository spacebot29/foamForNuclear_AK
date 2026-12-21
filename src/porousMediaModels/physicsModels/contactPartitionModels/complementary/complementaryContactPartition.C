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

\*---------------------------------------------------------------------------*/

#include "FSPair.H"
#include "complementaryContactPartition.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace contactPartitionModels
{
    defineTypeNameAndDebug(complementary, 0);
    addToRunTimeSelectionTable
    (
        contactPartitionModel,
        complementary,
        contactPartitionModels
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::contactPartitionModels::complementary::complementary
(
    const FSPair& pair,
    const dictionary& dict,
    const objectRegistry& objReg
)
:
    contactPartitionModel
    (
        pair,
        dict,
        objReg
    ),
    complementaryModel_(nullptr)
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::contactPartitionModel&
Foam::contactPartitionModels::complementary::other() const
{
    if (complementaryModel_ == nullptr)
    {
        HashTable<const contactPartitionModel*> models
        (
            mesh_.lookupClass<contactPartitionModel>()
        );
        forAllConstIters(models, iter)
        {
            if (iter.val() != this)
            {
                complementaryModel_ = iter.val();
            }
        }
        if
        (
            complementaryModel_ == nullptr
         || isA<complementary>(*complementaryModel_)
        )
        {
            FatalErrorInFunction
                << "the contact partitions of both structure pairs are "
                << "complementary (the default where pairGeometryModels "
                << "gives none): give a contactPartitionModel for at least "
                << "one of the pairs <fluid>.structure"
                << exit(FatalError);
        }
    }
    return *complementaryModel_;
}

Foam::scalar Foam::contactPartitionModels::complementary::value
(
    const label& celli
) const
{
    return 1.0 - other().value(celli);
}

void Foam::contactPartitionModels::complementary::correctField
(
    volScalarField& f
)
{
    const contactPartitionModel& o(other());
    forAll(mesh_.cells(), i)
    {
        f[i] = 1.0 - o.value(i);
    }
    f.correctBoundaryConditions();
}

// ************************************************************************* //
