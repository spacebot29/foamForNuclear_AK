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
    Foam::neutronicsModels::drivelineFeedback

Description
    Control-rod driveline reactivity term of point kinetics: the expansion
    of the driveline from the change of the average temperature of its
    structure (fieldAverageFeedback) from the reference,

    \f[
        \Delta z = c_{exp} (\bar{T} - \bar{T}_{ref})
    \f]

    with the absolute expansion coefficient \f$c_{exp}\f$ [m/K], and the
    reactivity interpolated at \f$\Delta z\f$ in the map of (insertion [m],
    reactivity [-]) pairs, the end values outside the map
    (interpolateReactivityMap).

    Dictionary entries, besides those of fieldAverageFeedback:
    \table
        Property             | Description                  | Required | Default
        expansionCoefficient | Expansion coefficient [m/K]  | yes      |
        reactivityMap        | (insertion [m], rho [-]) map | no       | ()
    \endtable

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the code was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    class for the driveline term

SourceFiles
    drivelineFeedback.C

\par Documentation
    drivelineFeedback.yaml

\*---------------------------------------------------------------------------*/

#ifndef drivelineFeedback_H
#define drivelineFeedback_H

#include "fieldAverageFeedback.H"
#include "Pair.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                      Class drivelineFeedback Declaration
\*---------------------------------------------------------------------------*/

class drivelineFeedback
:
    public fieldAverageFeedback
{
    // Private Data

        //- Absolute expansion coefficient of the driveline [m/K]
        const scalar expansionCoefficient_;

        //- Pairs of control rod insertion [m] (with respect to a
        //  reference) and reactivity [-]
        const List<Pair<scalar>> reactivityMap_;

        //- Driveline expansion at the last evaluation [m]
        scalar expansion_;


protected:

    // Protected Member Functions

        //- Driveline reactivity [-]; sets the expansion
        virtual scalar calcReactivity() override;


public:

    //- Runtime type information
    TypeName("drivelineFeedback");


    // Constructors

        //- Construct from the name of the term, its dictionary and the
        //  container
        drivelineFeedback
        (
            const word& name,
            const dictionary& dict,
            pointKineticsFeedback& feedback
        );


    //- Destructor
    virtual ~drivelineFeedback() = default;


    // Member Functions

        //- Write the average temperature, its reference and the expansion
        virtual void writeState(Ostream& os) const override;


    // Access

        //- Driveline expansion at the last evaluation [m]
        scalar expansion() const noexcept
        {
            return expansion_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
