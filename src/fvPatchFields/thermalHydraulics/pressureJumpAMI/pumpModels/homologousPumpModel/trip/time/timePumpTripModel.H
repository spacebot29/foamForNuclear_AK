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
    Foam::timePumpTripModel

Description
    Pump trip model that trips the pump at a fixed simulation time.

Usage
    \table
        Property  | Description                       | Required | Default
        type      | time                              | yes      |
        tripTime  | simulation time of pump trip [s]  | yes      |
    \endtable

    Example:
    \verbatim
    trip
    {
        type      time;
        tripTime  5.0;
    }
    \endverbatim

SourceFiles
    timePumpTripModel.C

\*---------------------------------------------------------------------------*/

#ifndef timePumpTripModel_H
#define timePumpTripModel_H

#include "pumpTripModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class timePumpTripModel Declaration
\*---------------------------------------------------------------------------*/

class timePumpTripModel
:
    public pumpTripModel
{
    scalar tripTime_;

public:

    TypeName("time");


    // Constructors

        timePumpTripModel
        (
            const fvMesh& mesh,
            const dictionary& dict
        );

        virtual ~timePumpTripModel() = default;


    // Member Functions

        virtual bool isTripped(scalar t) const override;

        virtual autoPtr<pumpTripModel> clone() const override;

        virtual void write(Ostream& os) const override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
