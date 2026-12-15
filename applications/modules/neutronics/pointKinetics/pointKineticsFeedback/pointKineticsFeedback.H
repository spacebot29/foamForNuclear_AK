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
    Foam::neutronicsModels::pointKineticsFeedback

Description
    Reactivity feedback of the pointKinetics solver: the reactivity terms
    (reactivityFeedback), summed in their order,

    \f[
        \rho = \rho_{eq} + \sum_j \rho_j
    \f]

    with the reactivity \f$\rho_{eq}\f$ removed by the drift of the
    precursors (liquid fuel), and the cell masks of the zones over which
    the terms average their fields, weighted by the square of the
    one-group flux (fieldAverageFeedback).

    Each term is built from a dictionary of its own keywords through
    reactivityFeedback::New. The input is the block of nuclearData

    \verbatim
    reactivityFeedback
    {
        <name>
        {
            type        <type of the term>;
            <keywords of the type>
        }
    }
    \endverbatim

    whose terms addBlockTerms() adds in the order written, once the fields
    of the solver exist (a term creates a field that the region does not
    have, see fieldAverageFeedback).

    addFlatKeywordTerms() builds the dictionaries from the flat keywords
    of nuclearData that point kinetics read before the block, so that
    existing cases keep working, and adds the terms in this order:
    externalReactivity (externalReactivityTimeProfile), Doppler
    (feedbackCoeffDoppler, law from fastNeutrons), the linear terms TFuel,
    TClad, TCool, rhoCool, TStruct and TStructMech (feedbackCoeff<name>),
    driveline (absoluteDrivelineExpansionCoeff, controlRodReactivityMap),
    GEM (GEMReactivityMap) and boronReactivity
    (boronReactivityTimeProfile). The averages use fuelFeedbackZones
    (Doppler, TFuel, TClad), coolFeedbackZones (TCool, rhoCool),
    structFeedbackZones (TStruct), structMechFeedbackZones (TStructMech)
    and drivelineFeedbackZones (driveline); an entry coolantFeedbackZones,
    which no version read, stops the run. Entries are copied as tokens,
    so the terms read the values of nuclearData exactly; the zone lists and
    the maps are read under their own keywords first, so that an error
    for invalid input names the keyword of nuclearData, and
    the fluid region of the GEM term is the fluidRegionName that the solver
    reads (nuclearData, else neutronicsProperties).

    Without the block the flat coefficients are required. With the block
    they are optional (0 when absent), the flat terms are built only for
    the names that the block does not define, and a flat keyword that
    only terms of the block would read stops the run (a term given both
    ways). The terms of the block follow the flat terms in the sum. A term
    of the block with the name of a flat term has its type, since the log
    prints it on the line of that term. The flat Doppler term has the
    reference key TFuelRef, also when the block defines TFuel. Terms that
    share a reference key must average the same field over the same zones
    (a TFuel term of the block shares TFuelRef with the flat Doppler term),
    and one GEM term at most is active (checked after the block).

    The averages of the terms are weighted sums over the cells of their
    masks, with the weights
    \f[
        w_c = \frac{\phi_c^2 V_c}{\sum_{c' \in m} \phi_{c'}^2 V_{c'}}
    \f]
    of each mask m (one-group flux \f$\phi\f$, cell volume \f$V\f$). The
    solver only rescales oneGroupFlux (powerFieldScaler), which leaves the
    weights unchanged, so they are computed at the first solve and kept.
    They are computed again at every solve once the mesh has moved (the
    mesh deformation of the base class solver can move it at every sweep;
    fvMesh::moving() stays true after the first motion) or changed its
    topology. The averages of all terms are reduced together, once per
    solve, and a field averaged over the same zones by two terms (Doppler
    and TFuel) is summed once.

    At each solve: correct() (averages), at the first solve of a run
    setReferences() (references read from reactorState, else the current
    averages), reactivity() (the terms and their sum), and the log lines
    of printReactivities() and printStates(): the lines of the flat
    terms, whichever way they were given, then one line per term of the
    block with a name of its own (reactivity and writeState()), which
    also prints a Selecting line when it is added. With the debug switch
    of reactivityFeedback the constructor prints the block equivalent to
    the flat keywords, with 17 significant digits.

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the code was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    container of the run-time selectable reactivity terms

SourceFiles
    pointKineticsFeedback.C

\par Documentation
    pointKineticsFeedback.yaml

\*---------------------------------------------------------------------------*/

#ifndef pointKineticsFeedback_H
#define pointKineticsFeedback_H

#include "reactivityFeedback.H"
#include "volFields.H"
#include "PtrList.H"
#include "wordList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                    Class pointKineticsFeedback Declaration
\*---------------------------------------------------------------------------*/

class pointKineticsFeedback
{
    // Private Data

        //- Mesh of the neutronics region
        const fvMesh& mesh_;

        //- One-group flux [1/m2/s], whose square weights the averages
        const volScalarField& oneGroupFlux_;

        //- reactorState, read by the terms at construction (restart)
        const dictionary& reactorState_;

        //- True on a restart of the solver
        const bool restart_;

        //- Cell zones of each mask (empty: all cells)
        List<wordList> maskZones_;

        //- Cells of each mask, in increasing order: the cells of its zones,
        //  all cells for a mask without zones
        List<labelList> maskCells_;

        //- Weights of each mask, one per cell of maskCells_: square of
        //  oneGroupFlux times the cell volume, normalised to a sum of 1
        //  over the mask [-]
        List<scalarField> maskWeights_;

        //- True once the weights are computed (first correct())
        bool weightsValid_;

        //- Field of each average (a field and a mask requested by a term)
        UPtrList<const volScalarField> averageFields_;

        //- Mask of each average
        labelList averageMasks_;

        //- Averages at the last correct(), in the units of their fields
        scalarList averages_;

        //- Reactivity terms, in summation order
        PtrList<reactivityFeedback> terms_;

        //- True once the references are set (first solve of the run).
        //  Later solves of the first time step (Picard sweeps) keep them,
        //  instead of reading back the values that reactorState holds
        //  rounded to writePrecision
        bool referencesSet_;


    // Private Member Functions

        //- Append the term name built from dict
        void addTerm(const word& name, const dictionary& dict);

        //- FatalIOError for an entry coolantFeedbackZones of nuclearData
        //  (never read: the coolant zones are coolFeedbackZones), for an
        //  entry reactivityFeedback that is not a dictionary and, with the
        //  block, for a flat keyword of nuclearData that only terms of the
        //  block would read
        void checkFlatKeywords(const dictionary& nuclearData) const;

        //- Add the terms of the flat keywords of nuclearData and
        //  neutronicsProperties (backward compatibility), except those
        //  that the reactivityFeedback block defines
        void addFlatKeywordTerms
        (
            const dictionary& nuclearData,
            const dictionary& neutronicsProperties,
            const word& fluidRegionName
        );

        //- FatalIOError (location block) for terms that share a reference
        //  key but not the field and the set of zones, or for more than
        //  one active GEM term
        void checkTerms(const dictionary& block) const;

        //- Index of the mask of the cell zones zones (empty: all cells),
        //  created at the first request; FatalError for an unknown zone
        label maskIndex(const wordList& zones);

        //- Set the weights of each mask to the square of oneGroupFlux
        //  times the cell volume, and return their integrals over the
        //  masks, reduced over the processors [1/m/s2]
        scalarList setWeights();

        //- Term called name; FatalError if there is none
        const reactivityFeedback& term(const word& name) const;

        //- Term called name, of type TermType
        template<class TermType>
        const TermType& term(const word& name) const
        {
            return refCast<const TermType>(term(name));
        }


public:

    // Constructors

        //- Construct the terms of the flat keywords of nuclearData and
        //  neutronicsProperties, with fluidRegionName the fluid region of
        //  the GEM term; reactorState holds the restart state when restart
        //  is true
        pointKineticsFeedback
        (
            const fvMesh& mesh,
            const volScalarField& oneGroupFlux,
            const dictionary& nuclearData,
            const dictionary& neutronicsProperties,
            const word& fluidRegionName,
            const dictionary& reactorState,
            const bool restart
        );

        //- No copy construct
        pointKineticsFeedback(const pointKineticsFeedback&) = delete;

        //- No copy assignment
        void operator=(const pointKineticsFeedback&) = delete;


    //- Destructor
    ~pointKineticsFeedback() = default;


    // Member Functions

        // For the terms

            //- Index of the average of field over the cell zones zones
            //  (empty: all cells), created at the first request (a term
            //  that averages the same field over the same zones gets the
            //  same index); FatalError for an unknown zone
            label averageIndex
            (
                const volScalarField& field,
                const wordList& zones
            );

            //- Average averagei at the last correct(), in the units of its
            //  field
            scalar average(const label averagei) const
            {
                return averages_[averagei];
            }


        // For the solver

            //- Add the terms of the reactivityFeedback block of
            //  nuclearData, in the order written, after the terms of the
            //  flat keywords (Selecting line for a term with a name of its
            //  own); called once, when the fields of the solver exist
            void addBlockTerms(const dictionary& nuclearData);

            //- Averages of the fields of the terms, weighted by the
            //  square of oneGroupFlux (once per solve), then correct() of
            //  the terms. The weights are computed at the first call, and
            //  again at every call once the mesh has moved or changed its
            //  topology (fvMesh::changing())
            void correct();

            //- References of the terms: the entries of reactorState, else
            //  the current averages, then set in reactorState (first solve
            //  of a run)
            void setReferences(dictionary& reactorState);

            //- Total reactivity [-]: precEquilibriumReactivity plus the
            //  terms evaluated at the current state and time, summed in
            //  order
            scalar reactivity(const scalar precEquilibriumReactivity);

            //- Set the restart state of the terms in reactorState
            void writeRestartState(dictionary& reactorState) const;

            //- Log lines of the reactivity terms [pcm]: the terms of the
            //  flat keywords, external reactivity to boron, then the terms
            //  of the block with names of their own, with their state
            void printReactivities() const;

            //- Log lines of the GEM reactivity [pcm] (when active), of the
            //  averages and the driveline expansion, and of the GEM sodium
            //  level (when active)
            void printStates() const;


    // Access

        //- Mesh of the neutronics region
        const fvMesh& mesh() const noexcept
        {
            return mesh_;
        }

        //- reactorState of the solver, updated during the run; the terms
        //  read their restart state from it at construction
        const dictionary& reactorState() const noexcept
        {
            return reactorState_;
        }

        //- True on a restart of the solver
        bool restart() const noexcept
        {
            return restart_;
        }

        //- True once setReferences() has run
        bool referencesSet() const noexcept
        {
            return referencesSet_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
