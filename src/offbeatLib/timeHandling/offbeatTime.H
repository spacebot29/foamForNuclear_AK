/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2017-2020 OpenFOAM Foundation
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
    Foam::offbeatTime

Description
    Extends the OpenFOAM Time class to support user-selectable time units
    (seconds, hours, or days). All time-dependent input tables and time-step
    criteria must be expressed in the selected unit.

    \par Documentation
        See the Time control section of the OFFBEAT users guide
        (documentation/sphinx/usersguide/OFFBEAT/running/time_control.rst).

SourceFiles
    offbeatTime.C

\*---------------------------------------------------------------------------*/

#ifndef offbeatTime_H
#define offbeatTime_H

#include "Time.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class offbeatTime Declaration
\*---------------------------------------------------------------------------*/

class offbeatTime
:
    public Time
{
    // Private data

    // Private Member Functions

        //- Adjust read time values
        void timeAdjustment();

public:

    //- Runtime type information
    TypeName("offbeatTime");

    // Public data
    
        //- Conversion factors from user time to time
        HashTable<scalar, word> conversionFactors_;

        //- User-selected time units
        word timeUnit_;


    // Constructors

        //- Construct from objectRegistry arguments
        offbeatTime
        (
            const word& name,
            const argList& args
        );

        //- Disallow default bitwise copy construction
        offbeatTime(const offbeatTime&) = delete;


    //- Destructor
    virtual ~offbeatTime()
    {}


    // Member Functions

        // Access

            //- Return time unit
            virtual word unit() const;

            //- Time unit of any Time, for messages: unit() of an
            //  offbeatTime, else " s" (e.g. the plain Time of GeN-Foam, whose
            //  user time is the time). Code that may run under GeN-Foam must
            //  not cast its Time to offbeatTime: it takes the user time from
            //  the virtual Time::timeToUserTime (e.g. timeOutputValue())
            static word userTimeUnit(const Time& runTime);

            //- Current user time
            inline scalar userTime() const
            {
                return timeToUserTime(this->value());
            }
            
        // Member Functions overriding the virtual functions in time

            //- Convert the user-time (e.g. hours) to real-time (s).
            virtual scalar userTimeToTime(const scalar userTime) const;

            //- Convert the real-time (s) into user-time (e.g. hours)
            virtual scalar timeToUserTime(const scalar t) const;

            //- Ratio between real-time and user-time
            virtual scalar timeToUserTimeRatio() const;

            //- Read the control dictionary and set the write controls etc.
            virtual void readDict();


        // Edit

            //- Read the controlDict and set all the parameters
            virtual bool read();


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const offbeatTime&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
