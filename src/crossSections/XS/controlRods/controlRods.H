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
    Foam::controlRods

Description
    Control rods of the cross sections (XS): the rods listed in
    constant/<region>/CRmove (read if present), each a cellZone of the mesh
    and a zone of nuclearData, with a follower cellZone. Heights are taken
    along the unit vector n of axialOrientation (neutronicsProperties,
    normalised by XS), h = C & n for a cell centre C. The tip of a rod is at
    the height

    \f[
        h_{tip} = h_{f,max} - d_0 - v \, (\min(\max(t, t_s), t_e) - t_s)
    \f]

    where h_f,max is the largest height of the cell centres of the follower,
    d_0 the entry initialDistanceFromMeshCR, v the speed (positive towards
    -n), and t_s and t_e the entries startTime and endTime, with t_e >= t_s
    (checked at construction), so that the tip moves from t_s to t_e and
    stays at its last height afterwards. Follower cells above the tip take
    the data of the rod zone, and rod cells below the tip those of the
    follower zone (every quantity, see XS). The tip is computed at
    construction and at each correct(), so that it follows a moving mesh.
    A rod name that is not a zone of nuclearData, a followerName that is not
    a cellZone or has no cells, and an endTime earlier than the startTime
    (endTime defaults to 0) stop with an error naming CRmove.
    Writes nothing.

\mainauthor
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the XS class, from which
    the code was moved;

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one class for the control rods

SourceFiles
    controlRods.C

\par Documentation
    controlRods.yaml

\*---------------------------------------------------------------------------*/

#ifndef controlRods_H
#define controlRods_H

#include "fvMesh.H"
#include "wordList.H"
#include "scalarList.H"
#include "boolList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class controlRods Declaration
\*---------------------------------------------------------------------------*/

class controlRods
{
    // Private Data

        //- Mesh of the neutronics region
        const fvMesh& mesh_;

        //- Unit vector of the motion: heights are C & axis_ (axialOrientation
        //  of neutronicsProperties, normalised) [-]
        const vector axis_;

        //- Name of each rod: its cellZone and its zone of nuclearData
        wordList names_;

        //- Name of the follower cellZone of each rod (followerName)
        wordList followerNames_;

        //- Time at which each rod starts to move (startTime) [s]
        scalarList startTime_;

        //- Time at which each rod stops (endTime) [s]
        scalarList endTime_;

        //- Speed of each rod, positive downwards (speed) [m/s]
        scalarList speed_;

        //- Distance of each tip below the top of its follower before the
        //  rod moves (initialDistanceFromMeshCR) [m]
        scalarList initialDistanceFromMesh_;

        //- Height of the tip of each rod at the current time [m]
        scalarList position_;

        //- True for the zones of nuclearData that are the zone of a rod
        boolList isRod_;

        //- True for the zones of nuclearData that are the follower of a rod
        boolList isFollower_;

        //- For each zone of nuclearData, the last rod whose rod or follower
        //  it is (0 if none)
        labelList zoneRod_;

        //- For each rod, the index of its rod zone among the zones of
        //  nuclearData (-1 if none)
        labelList rodDataZone_;

        //- For each rod, the index of its follower zone among the zones of
        //  nuclearData (-1 if none)
        labelList followerDataZone_;


    // Private Member Functions

        //- Height of the tip of rod rodI at the current time [m]
        scalar tipPosition(const label rodI) const;


public:

    // Constructors

        //- Construct from the mesh, the zone names of nuclearData and the
        //  unit vector of the motion; read CRmove and set the tip positions
        //  at the current time
        controlRods
        (
            const fvMesh& mesh,
            const wordList& zoneNames,
            const vector& axis
        );

        //- No copy construct
        controlRods(const controlRods&) = delete;

        //- No copy assignment
        void operator=(const controlRods&) = delete;


    //- Destructor
    ~controlRods() = default;


    // Member Functions

        //- Set the tip positions at the current time
        void correct();

        //- Index among the zones of nuclearData of the zone whose data cell
        //  cellI of zone zoneI of nuclearData takes: the rod zone for a
        //  follower cell above the tip, the follower zone for a rod cell
        //  below the tip, zoneI otherwise
        label dataZone(const label zoneI, const label cellI) const;


    // Access

        //- Number of rods
        label size() const noexcept
        {
            return names_.size();
        }

        //- True if zone zoneI of nuclearData is the zone or the follower of
        //  a rod, so that its cells can take the data of another zone
        bool isRodOrFollower(const label zoneI) const
        {
            return isRod_[zoneI] || isFollower_[zoneI];
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
