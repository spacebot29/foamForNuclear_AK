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
    Foam::neutronicsModels::timeProfileReactivity

Description
    Reactivity term of point kinetics given as a function of time: the
    value of a time profile (table, Function1 or FMU input) at the current
    time t,

    \f[
        \rho_j = r(t) ,
    \f]

    0 without a profile. The flat keywords of nuclearData give two
    such terms, the external reactivity (externalReactivityTimeProfile)
    and the boron reactivity (boronReactivityTimeProfile).

    Dictionary entries:
    \table
        Property    | Description                        | Required | Default
        timeProfile | Time profile of the reactivity [-] | no       | 0
    \endtable

    The profile is constructed in place and never copied: an FMU input
    hands the address of its value to the data layer at construction.

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the code was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one class for the time-profile terms

SourceFiles
    timeProfileReactivity.C

\par Documentation
    timeProfileReactivity.yaml

\*---------------------------------------------------------------------------*/

#ifndef timeProfileReactivity_H
#define timeProfileReactivity_H

#include "reactivityFeedback.H"
#include "timeProfile.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                    Class timeProfileReactivity Declaration
\*---------------------------------------------------------------------------*/

class timeProfileReactivity
:
    public reactivityFeedback
{
    // Private Data

        //- Time of the run
        const Time& runTime_;

        //- Time profile of the reactivity [-]; value() keeps the state of
        //  an FMU input
        timeProfile profile_;


protected:

    // Protected Member Functions

        //- Value of the profile at the current time [-]
        virtual scalar calcReactivity() override;


public:

    //- Runtime type information
    TypeName("timeProfileReactivity");


    // Constructors

        //- Construct from the name of the term, its dictionary and the
        //  container
        timeProfileReactivity
        (
            const word& name,
            const dictionary& dict,
            pointKineticsFeedback& feedback
        );


    //- Destructor
    virtual ~timeProfileReactivity() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
