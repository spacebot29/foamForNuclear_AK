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
    Foam::neutronicsModels::fieldAverageFeedback

Description
    Abstract base class of the reactivity terms that depend on the average
    of a field over cell zones, weighted by the square of the one-group
    flux:

    \f[
        \bar{x} = \frac{\int_V \phi^2 x \, m \, dV}{\int_V \phi^2 m \, dV}
    \f]

    where \f$m\f$ is 1 in the cells of the zones (all cells without zones)
    and 0 elsewhere, and on its reference \f$\bar{x}_{ref}\f$: the entry
    referenceKey of reactorState on a restart, else the average at the
    first solve of the run, stored in reactorState. Terms that share a
    referenceKey must average the same field over the same zones
    (checked by pointKineticsFeedback).

    Dictionary entries:
    \table
        Property     | Description                       | Required | Default
        field        | Field of the neutronics region    | yes      |
        zones        | Cell zones of the average         | no       | all cells
        referenceKey | reactorState key of the reference | no       | <name>Ref
    \endtable

    When the neutronics region has no field of this name the term creates
    it (dimensionless, 0, read from the start time if present, written),
    so that the mappings of regionsDict, which fill only existing fields,
    can fill it; the log says so. The field is created only when the start
    time has a file of this name or a mapping of regionsDict
    (mappings/<region>/<source region>/targetFields) lists it; any other
    name stops the run with the list of the fields of the region, so that
    a misspelled name does not give a field of zeros.

    Derived classes: dopplerFeedback, linearFieldFeedback,
    drivelineFeedback.

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the feedback averages and references were moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    class for the terms that depend on field averages

SourceFiles
    fieldAverageFeedback.C

\par Documentation
    fieldAverageFeedback.yaml

\*---------------------------------------------------------------------------*/

#ifndef fieldAverageFeedback_H
#define fieldAverageFeedback_H

#include "reactivityFeedback.H"
#include "volFields.H"
#include "wordList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                    Class fieldAverageFeedback Declaration
\*---------------------------------------------------------------------------*/

class fieldAverageFeedback
:
    public reactivityFeedback
{
    // Private Data

        //- Container of the term: weights and averages
        const pointKineticsFeedback& feedback_;

        //- Averaged field when the neutronics region has none of its name:
        //  created by the term; empty otherwise
        autoPtr<volScalarField> fieldPtr_;

        //- Averaged field of the neutronics region
        const volScalarField& field_;

        //- Cell zones of the average (empty: all cells)
        const wordList zones_;

        //- Index of the average of field_ over zones_ in the container
        const label averagei_;

        //- Entry of reactorState that holds the reference
        const word referenceKey_;

        //- Average at the last correct(), in the units of the field
        scalar average_;

        //- Reference average, in the units of the field
        scalar reference_;


public:

    // Constructors

        //- Construct from the name of the term, its dictionary and the
        //  container
        fieldAverageFeedback
        (
            const word& name,
            const dictionary& dict,
            pointKineticsFeedback& feedback
        );


    //- Destructor
    virtual ~fieldAverageFeedback() = default;


    // Member Functions

        //- Average of the field, weighted by the square of oneGroupFlux
        //  (computed by the container)
        virtual void correct() override;

        //- Reference: the referenceKey entry of reactorState, or the
        //  current average
        virtual void readReference(const dictionary& reactorState) override;

        //- Set the referenceKey entry of reactorState to the reference
        virtual void writeReference(dictionary& reactorState) const override;

        //- Write the average and the reference, in the units of the field
        virtual void writeState(Ostream& os) const override;


    // Access

        //- Averaged field
        const volScalarField& field() const noexcept
        {
            return field_;
        }

        //- Cell zones of the average (empty: all cells)
        const wordList& zones() const noexcept
        {
            return zones_;
        }

        //- Entry of reactorState that holds the reference
        const word& referenceKey() const noexcept
        {
            return referenceKey_;
        }

        //- Average at the last correct()
        scalar average() const noexcept
        {
            return average_;
        }

        //- Reference average
        scalar reference() const noexcept
        {
            return reference_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
