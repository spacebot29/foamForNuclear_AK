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
    Foam::neutronicsModels::reactivityFeedback

Description
    Abstract base class of the terms of the point-kinetics reactivity, held
    by pointKineticsFeedback and summed in its order:

    \f[
        \rho = \rho_{eq} + \sum_j \rho_j
    \f]

    Each term is built from a dictionary of its own keywords, whose type
    entry selects the derived class (run-time selection): dopplerFeedback,
    linearFieldFeedback, drivelineFeedback, GEMFeedback,
    timeProfileReactivity. The dictionaries are the entries of the
    reactivityFeedback block of nuclearData, or are built from the flat
    keywords of older versions (pointKineticsFeedback). At each solve the
    container calls correct() (the averages of the fields a term depends
    on), at the first solve of a run readReference() for every term and
    then writeReference(), and then evaluate(), which keeps the reactivity
    of the term for the log.

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the reactivity terms were moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    run-time selectable reactivity terms

SourceFiles
    reactivityFeedback.C

\par Documentation
    reactivityFeedback.yaml

\*---------------------------------------------------------------------------*/

#ifndef reactivityFeedback_H
#define reactivityFeedback_H

#include "volFieldsFwd.H"
#include "dictionary.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

// Forward Declarations
class pointKineticsFeedback;

/*---------------------------------------------------------------------------*\
                     Class reactivityFeedback Declaration
\*---------------------------------------------------------------------------*/

class reactivityFeedback
{
    // Private Data

        //- Name of the term, the keyword of its dictionary
        const word name_;

        //- Reactivity of the term at the last evaluate() [-]
        scalar reactivity_;


protected:

    // Protected Member Functions

        //- Reactivity of the term at the current state and time [-]
        virtual scalar calcReactivity() = 0;


public:

    //- Runtime type information
    TypeName("reactivityFeedback");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            reactivityFeedback,
            dictionary,
            (
                const word& name,
                const dictionary& dict,
                pointKineticsFeedback& feedback
            ),
            (name, dict, feedback)
        );


    // Constructors

        //- Construct with the name of the term
        explicit reactivityFeedback(const word& name);

        //- No copy construct
        reactivityFeedback(const reactivityFeedback&) = delete;

        //- No copy assignment
        void operator=(const reactivityFeedback&) = delete;


    // Selectors

        //- Select the term named name of the type given by the type entry
        //  of dict; feedback gives the masks of the cell zones, the mesh
        //  and the restart state
        static autoPtr<reactivityFeedback> New
        (
            const word& name,
            const dictionary& dict,
            pointKineticsFeedback& feedback
        );


    //- Destructor
    virtual ~reactivityFeedback() = default;


    // Member Functions

        //- Update the field averages the term depends on, weighted by
        //  weight (the square of oneGroupFlux) [1/m4/s2]; nothing by
        //  default
        virtual void correct(const volScalarField& weight);

        //- Take the reference state from reactorState, or the current
        //  state where reactorState has none (first solve of a run);
        //  nothing by default
        virtual void readReference(const dictionary& reactorState);

        //- Set the reference state in reactorState; nothing by default
        virtual void writeReference(dictionary& reactorState) const;

        //- Compute the reactivity of the term at the current state and
        //  time [-] and keep it for reactivity()
        scalar evaluate();

        //- Set the state a restart needs in reactorState; nothing by
        //  default
        virtual void writeRestartState(dictionary& reactorState) const;

        //- Write the state of the term after its reactivity, in the log
        //  line of a term with a name of its own; nothing by default
        virtual void writeState(Ostream& os) const;


    // Access

        //- Name of the term
        const word& name() const noexcept
        {
            return name_;
        }

        //- Reactivity of the term at the last evaluate() [-]
        scalar reactivity() const noexcept
        {
            return reactivity_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
