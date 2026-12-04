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

\*---------------------------------------------------------------------------*/

#include "controlRods.H"
#include "IOdictionary.H"
#include "volFields.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::controlRods::tipPosition(const label rodI) const
{
    // Recalculated at each call in case the mesh has moved
    const label followerZoneId =
        mesh_.cellZones().findZoneID(followerNames_[rodI]);

    if (followerZoneId == -1)
    {
        Warning
            << "Control rod with follower: " << followerNames_[rodI]
            << " does not exists"
            << endl;
    }

    // Largest height of the cell centres of the follower, from -100 m
    const scalarField centres(mesh_.C().primitiveField() & vector(0, 0, 1));

    scalar cellHeight(-100.0);
    scalar maxFollowerHeight(cellHeight);

    for (const label cellI : mesh_.cellZones()[followerZoneId])
    {
        maxFollowerHeight = max(cellHeight, centres[cellI]);

        cellHeight = maxFollowerHeight;
    }

    reduce(maxFollowerHeight, maxOp<scalar>());

    const scalar initialPosition =
        maxFollowerHeight - initialDistanceFromMesh_[rodI];

    const scalar t = mesh_.time().value();

    if (t < endTime_[rodI])
    {
        return
            initialPosition
          - speed_[rodI]*(max(t, startTime_[rodI]) - startTime_[rodI]);
    }

    return initialPosition - speed_[rodI]*(endTime_[rodI] - startTime_[rodI]);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::controlRods::controlRods
(
    const fvMesh& mesh,
    const wordList& zoneNames
)
:
    mesh_(mesh),
    names_(),
    followerNames_(),
    startTime_(),
    endTime_(),
    speed_(),
    initialDistanceFromMesh_(),
    position_(),
    isRod_(zoneNames.size(), false),
    isFollower_(zoneNames.size(), false),
    zoneRod_(zoneNames.size(), 0),
    rodDataZone_(),
    followerDataZone_()
{
    const IOdictionary CRmove
    (
        IOobject
        (
            "CRmove",
            mesh.time().constant(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        )
    );

    const PtrList<entry> rods
    (
        CRmove.getOrDefault("zones", PtrList<entry>(0))
    );

    names_.resize(rods.size());
    followerNames_.resize(rods.size());
    startTime_.resize(rods.size());
    endTime_.resize(rods.size());
    speed_.resize(rods.size());
    initialDistanceFromMesh_.resize(rods.size());
    position_.resize(rods.size());

    Info<< "Number of control rods: " << rods.size() << endl;
    forAll(rods, rodI)
    {
        const dictionary& rodDict = rods[rodI].dict();

        names_[rodI] = rods[rodI].keyword();
        startTime_[rodI] = rodDict.getOrDefault("startTime", 0.0);
        endTime_[rodI] = rodDict.getOrDefault("endTime", 0.0);
        speed_[rodI] = rodDict.getOrDefault("speed", 0.0);
        followerNames_[rodI] = word(rodDict.lookup("followerName"));
        initialDistanceFromMesh_[rodI] =
            rodDict.getOrDefault("initialDistanceFromMeshCR", 0.0);

        position_[rodI] = tipPosition(rodI);

        Info<< "Control rod " << names_[rodI]
            << " in position: " << position_[rodI]
            << endl;
    }

    // Rod and follower zones among the zones of nuclearData: the last rod
    // that names a zone sets its rod index
    forAll(zoneNames, zoneI)
    {
        forAll(names_, rodI)
        {
            if (zoneNames[zoneI] == names_[rodI])
            {
                isRod_[zoneI] = true;
                zoneRod_[zoneI] = rodI;
            }
            if (zoneNames[zoneI] == followerNames_[rodI])
            {
                isFollower_[zoneI] = true;
                zoneRod_[zoneI] = rodI;
            }
        }
    }

    // Data zones of each rod and follower: the first zone of nuclearData
    // with the name
    rodDataZone_.resize(names_.size());
    followerDataZone_.resize(names_.size());
    forAll(names_, rodI)
    {
        rodDataZone_[rodI] = zoneNames.find(names_[rodI]);
        followerDataZone_[rodI] = zoneNames.find(followerNames_[rodI]);
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::controlRods::correct()
{
    forAll(names_, rodI)
    {
        position_[rodI] = tipPosition(rodI);

        Info<< "Control rod " << names_[rodI]
            << " in position: " << position_[rodI]
            << endl;
    }
}


Foam::label Foam::controlRods::dataZone
(
    const label zoneI,
    const label cellI
) const
{
    label zone = zoneI;

    if
    (
        isFollower_[zoneI]
     && mesh_.C()[cellI].z() > position_[zoneRod_[zoneI]]
     && rodDataZone_[zoneRod_[zoneI]] != -1
    )
    {
        zone = rodDataZone_[zoneRod_[zoneI]];
    }

    if
    (
        isRod_[zoneI]
     && mesh_.C()[cellI].z() < position_[zoneRod_[zoneI]]
     && followerDataZone_[zoneRod_[zoneI]] != -1
    )
    {
        zone = followerDataZone_[zoneRod_[zoneI]];
    }

    return zone;
}


// ************************************************************************* //
