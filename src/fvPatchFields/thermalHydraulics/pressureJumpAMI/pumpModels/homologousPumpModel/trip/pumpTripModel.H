/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2506                                                  |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::pumpTripModel

Description
    Abstract base class for pump trip condition models used by
    pumpInertiaModel.  A trip model answers a single question each time step:
    "has the pump been tripped yet?".

    The caller (pumpInertiaModel) latches the result — once isTripped()
    returns true the inertia ODE takes over and isTripped() is never called
    again.

    Concrete implementations:
      - timePumpTripModel   : trip at a fixed simulation time
      - codedPumpTripModel  : user-supplied C++ snippet, full field access

SourceFiles
    pumpTripModel.C

\*---------------------------------------------------------------------------*/

#ifndef pumpTripModel_H
#define pumpTripModel_H

#include "dictionary.H"
#include "fvMesh.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class pumpTripModel Declaration
\*---------------------------------------------------------------------------*/

class pumpTripModel
{
protected:

    // Protected data

        const fvMesh& mesh_;


public:

    TypeName("pumpTripModel");

    declareRunTimeSelectionTable
    (
        autoPtr,
        pumpTripModel,
        dictionary,
        (
            const fvMesh& mesh,
            const dictionary& dict
        ),
        (mesh, dict)
    );


    // Constructors

        pumpTripModel(const fvMesh& mesh, const dictionary& dict);

        virtual ~pumpTripModel() = default;


    // Selectors

        static autoPtr<pumpTripModel> New
        (
            const fvMesh& mesh,
            const dictionary& dict
        );


    // Member Functions

        //- Return true if the trip condition is satisfied at time t.
        //  mesh_ is available for field lookups.
        virtual bool isTripped(scalar t) const = 0;

        //- Clone for autoPtr copy semantics
        virtual autoPtr<pumpTripModel> clone() const = 0;

        //- Write settings to stream
        virtual void write(Ostream& os) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
