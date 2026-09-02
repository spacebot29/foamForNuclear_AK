/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::timeHandling

Description
    Manages adaptive time-step and write-time control for OFFBEAT simulations.
    Reads time-step limits from `controlDict` and adjusts `deltaT` each step.

    \par Documentation
        See the Time control section of the OFFBEAT users guide
        (documentation/sphinx/usersguide/OFFBEAT/running/time_control.rst).

SourceFiles
    timeHandling.C

\mainauthor
    A. Scolaro - EPFL (ECOLE POLYTECHNIQUE FEDERALE DE LAUSANNE, Switzerland, 
    Laboratory for Reactor Physics and Systems Behaviour)

\contribution
    E. Brunetto, C. Fiorina - EPFL\n
    I. Clifford - PSI (Paul Scherrer Institut, Switzerland)\n

\date 
    November 2021

\*---------------------------------------------------------------------------*/

#ifndef timeHandling_H
#define timeHandling_H

#include "offbeatTime.H"
#include "fvMesh.H"
#include "IOdictionary.H"
#include "Table.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class timeHandling Declaration
\*---------------------------------------------------------------------------*/

class timeHandling
{
    // Private data
    
        //- Reference to object fvMesh
        const fvMesh& mesh_;

        //- Non-const reference to runTime
        offbeatTime& runTime_;

        //- Adjustable time-step 
        bool adjustTimeStep_;

        //- Maximum time increment
        scalar maxDeltaT_;

        //- Minimum time increment
        scalar minDeltaT_;

        //- Last time marker;
        scalar lastTimeMarker_;

        //- Multiplier for maximum time step increase
        scalar maxDeltaTMult_;

        // //- Multiplier for maximum time step decrease
        // scalar minDeltaTMult_;

        //- Adjustable time-step writing
        bool adjustWriteTimeStep_;

        //- List of writing time steps 
        autoPtr<scalarField> writingTimeList_;
        
    // Private Member Functions

        //- Disallow default bitwise copy construct
        timeHandling(const timeHandling&);

        //- Disallow default bitwise assignment
        void operator=(const timeHandling&);

protected:
    
    // Protected data  
        
public:

    // Constructors

        //- Construct from mesh
        timeHandling(const fvMesh&, offbeatTime& runTime);
        

    //- Destructor
    ~timeHandling()
    {};


    // Access functions


    // Member Functions

        //- Set time step size (in seconds)
        void setDeltaT(const scalar deltaT);

        //- Set last time marker (in seconds) after which the simulation is stopped
        void setLastTimeMarker(scalar timeMarker)
        {
            lastTimeMarker_ = timeMarker;
        }

        //- Return true if a write is pending
        bool write();
    
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
