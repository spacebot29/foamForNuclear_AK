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

Class
    Foam::phaseChangeModels::forcedConstantPhaseChange

Description
    Phase change model with a constant mass transfer rate (kg/m3/s, positive
    from fluid1 to fluid2) in the cell zones listed in regions. The value is
    written into dmdt at construction and correctInterfacialDmdt() does
    nothing, so the interfacial mass transfer dmdtI stays 0. Note that
    phaseChangeModel::correct() then sets dmdt = dmdtI + dmdtW, which
    replaces the value written at construction.

    Dict example
    \verbatim
    phaseChangeModel
    {
        type            forcedConstant;
        value           0.1;            //- kg/m3/s, fluid1 to fluid2
        regions         (zone1 zone2);  //- cellZones

        latentHeatModel
        {
            type        FinkLeibowitz;
        }

        saturationModel
        {
            type       "BrowningPotter";
        }
    }
    \endverbatim

SourceFiles
    forcedConstantPhaseChange.C

\*---------------------------------------------------------------------------*/

#ifndef forcedConstantPhaseChange_H
#define forcedConstantPhaseChange_H

#include "phaseChangeModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace phaseChangeModels
{

/*---------------------------------------------------------------------------*\
                         Class forcedConstantPhaseChange Declaration
\*---------------------------------------------------------------------------*/

class forcedConstantPhaseChange
:
    public phaseChangeModel
{
public:

    TypeName("forcedConstant");

    //- Constructors

        //- Construct from a dictionary
        forcedConstantPhaseChange
        (
            FFPair& pair,
            const dictionary& dict
        );

        //- Destructor
        virtual ~forcedConstantPhaseChange(){}

    //- Member Functions

        //- Return mass transfer term
        virtual void correctInterfacialDmdt();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace phaseChangeModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
