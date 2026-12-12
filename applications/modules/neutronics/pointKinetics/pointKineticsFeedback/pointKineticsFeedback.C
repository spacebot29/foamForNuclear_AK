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


\*---------------------------------------------------------------------------*/

#include "pointKineticsFeedback.H"
#include "dopplerFeedback.H"
#include "linearFieldFeedback.H"
#include "drivelineFeedback.H"
#include "GEMFeedback.H"
#include "timeProfileReactivity.H"
#include "zoneMask.H"
#include "Pair.H"
#include "primitiveEntry.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

//- Keyword of the block of nuclearData that gives the reactivity terms
const char* const blockKeyword = "reactivityFeedback";


//- A reactivity term of the flat keywords
struct flatTerm
{
    //- Name of the term
    Foam::word name;

    //- Type of the term
    Foam::word type;

    //- Keywords of nuclearData that the term reads: coefficient and zones
    //  (Doppler and the linear terms); expansion coefficient, map and
    //  zones (driveline); map, level reference and flow face zone (GEM);
    //  time profile (external and boron reactivity)
    Foam::wordList keywords;

    //- Label of the line of the term in printReactivities(); empty for
    //  GEM, which printStates() prints when it is active
    const char* label;

    //- Unit of the average in printStates(), for the linear terms; empty
    //  for the others
    const char* unit;
};


//- The terms of the flat keywords in summation order. The table drives
//  addFlatKeywordTerms(), checkFlatKeywords(), the type check of the
//  block terms with these names and the log lines of printReactivities()
//  and printStates() (fuelFeedbackZones and coolFeedbackZones are read by
//  more than one term)
const Foam::List<flatTerm>& flatTerms()
{
    using namespace Foam;
    using namespace Foam::neutronicsModels;

    static const List<flatTerm> terms
    ({
        {
            "externalReactivity",
            timeProfileReactivity::typeName,
            {"externalReactivityTimeProfile"},
            "extReactivity",
            ""
        },
        {
            "Doppler",
            dopplerFeedback::typeName,
            {"feedbackCoeffDoppler", "fuelFeedbackZones"},
            "Doppler (fast)",
            ""
        },
        {
            "TFuel",
            linearFieldFeedback::typeName,
            {"feedbackCoeffTFuel", "fuelFeedbackZones"},
            "TFuel",
            "K"
        },
        {
            "TClad",
            linearFieldFeedback::typeName,
            {"feedbackCoeffTClad", "fuelFeedbackZones"},
            "TClad",
            "K"
        },
        {
            "TCool",
            linearFieldFeedback::typeName,
            {"feedbackCoeffTCool", "coolFeedbackZones"},
            "TCool",
            "K"
        },
        {
            "rhoCool",
            linearFieldFeedback::typeName,
            {"feedbackCoeffRhoCool", "coolFeedbackZones"},
            "rhoCool",
            "kg/m3"
        },
        {
            "TStruct",
            linearFieldFeedback::typeName,
            {"feedbackCoeffTStruct", "structFeedbackZones"},
            "TStruct",
            "K"
        },
        {
            "TStructMech",
            linearFieldFeedback::typeName,
            {"feedbackCoeffTStructMech", "structMechFeedbackZones"},
            "TStructMech",
            "K"
        },
        {
            "driveline",
            drivelineFeedback::typeName,
            {
                "absoluteDrivelineExpansionCoeff",
                "controlRodReactivityMap",
                "drivelineFeedbackZones"
            },
            "driveline",
            ""
        },
        {
            "GEM",
            GEMFeedback::typeName,
            {"GEMReactivityMap", "GEMSodiumLevelRef", "GEMFlowFaceZone"},
            "",
            ""
        },
        {
            "boronReactivity",
            timeProfileReactivity::typeName,
            {"boronReactivityTimeProfile"},
            "Boron",
            ""
        }
    });

    return terms;
}


//- Label of a line of printReactivities() and printStates(), padded to
//  the width of the longest label, "Doppler (fast)", plus one blank
Foam::string paddedLabel(const char* label)
{
    Foam::string padded(label);
    padded.resize(15, ' ');
    return padded;
}


//- True if name is the name of a term of the flat keywords
bool isFlatTerm(const Foam::word& name)
{
    for (const flatTerm& flat : flatTerms())
    {
        if (flat.name == name)
        {
            return true;
        }
    }

    return false;
}


//- True if the reactivityFeedback block (nullptr: none) has the term name
bool inBlock(const Foam::dictionary* blockPtr, const Foam::word& name)
{
    return blockPtr && blockPtr->found(name, Foam::keyType::LITERAL);
}


//- Dictionary of a term: its name for messages and its type
Foam::dictionary termDict
(
    const Foam::dictionary& nuclearData,
    const Foam::word& name,
    const Foam::word& type
)
{
    Foam::dictionary dict;
    dict.name() = nuclearData.name()/name;
    dict.add("type", type);
    return dict;
}


//- Add keyword with the exact value: one token, not a value formatted
//  with the write precision, as dictionary::add of a scalar would give
void addValue
(
    Foam::dictionary& dict,
    const Foam::word& keyword,
    const Foam::scalar value
)
{
    dict.add(new Foam::primitiveEntry(keyword, Foam::token(value)));
}


//- Copy the entry flatKey of from, if present, into to as keyword. The
//  tokens are copied, so the values are exact
void copyEntry
(
    const Foam::dictionary& from,
    const Foam::word& flatKey,
    Foam::dictionary& to,
    const Foam::word& keyword
)
{
    const Foam::entry* eptr = from.findEntry(flatKey);

    if (eptr)
    {
        Foam::autoPtr<Foam::entry> copy(eptr->clone(to));
        copy->keyword() = keyword;
        to.add(copy.release());
    }
}


//- Copy the zone list flatKey of nuclearData, if present, into dict as
//  zones. The list is read under flatKey first, so that the error for a
//  malformed list names the keyword and the file of the input
void copyZones
(
    const Foam::dictionary& nuclearData,
    const Foam::word& flatKey,
    Foam::dictionary& dict
)
{
    (void)nuclearData.getOrDefault<Foam::wordList>(flatKey, Foam::wordList());
    copyEntry(nuclearData, flatKey, dict, "zones");
}


//- Copy the time profile flatKey of nuclearData, if present, into dict as
//  timeProfile, with the name of the original (messages, FMU input log
//  line)
void copyTimeProfile
(
    const Foam::dictionary& nuclearData,
    const Foam::word& flatKey,
    Foam::dictionary& dict
)
{
    if (nuclearData.found(flatKey))
    {
        const Foam::dictionary& profile(nuclearData.subDict(flatKey));
        dict.add("timeProfile", profile);
        dict.subDict("timeProfile").name() = profile.name();
    }
}


//- Cells of the cell zones zones of mesh (all cells if zones is empty), in
//  increasing order; a name that is not a cell zone stops the run
Foam::labelList zoneCells
(
    const Foam::polyMesh& mesh,
    const Foam::wordList& zones
)
{
    using namespace Foam;

    scalarField mask(mesh.nCells(), 0.0);
    neutronicsModels::setZoneMask(mesh, zones, mask);

    labelList cells(mesh.nCells());
    label n = 0;
    forAll(mask, celli)
    {
        if (mask[celli] != 0)
        {
            cells[n++] = celli;
        }
    }
    cells.resize(n);

    return cells;
}

} // End anonymous namespace


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::neutronicsModels::pointKineticsFeedback::addTerm
(
    const word& name,
    const dictionary& dict
)
{
    terms_.push_back(reactivityFeedback::New(name, dict, *this));
}


void Foam::neutronicsModels::pointKineticsFeedback::checkFlatKeywords
(
    const dictionary& nuclearData
) const
{
    // coolantFeedbackZones, written in some inputs, was never read: the
    // coolant terms averaged over the whole mesh, without a message
    if (nuclearData.found("coolantFeedbackZones", keyType::LITERAL))
    {
        FatalIOErrorInFunction(nuclearData)
            << "No version reads coolantFeedbackZones: earlier versions"
            << " ignored the list without a message and averaged the coolant"
            << " temperature and density (TCool, rhoCool) over the whole"
            << " mesh. Rename it to coolFeedbackZones (flat keywords), or"
            << " give the zones in the TCool and rhoCool terms of the "
            << blockKeyword << " block"
            << exit(FatalIOError);
    }

    // An entry of this name that is not a dictionary would be taken for an
    // absent block
    const entry* blockEntryPtr(nuclearData.findEntry(blockKeyword));

    if (blockEntryPtr && !blockEntryPtr->dictPtr())
    {
        FatalIOErrorInFunction(nuclearData)
            << "Entry " << blockKeyword << " is not a dictionary: give each"
            << " reactivity term as a sub-dictionary named after the term,"
            << " " << blockKeyword << " { <name> { type <type>; ... } }"
            << exit(FatalIOError);
    }

    const dictionary* blockPtr(nuclearData.findDict(blockKeyword));

    if (!blockPtr)
    {
        return;
    }

    // A keyword that only terms of the block would read would be ignored
    for (const flatTerm& flat : flatTerms())
    {
        for (const word& key : flat.keywords)
        {
            if (!nuclearData.found(key))
            {
                continue;
            }

            wordList readers;
            bool read(false);
            for (const flatTerm& other : flatTerms())
            {
                if (other.keywords.found(key))
                {
                    readers.push_back(other.name);
                    read = read || !inBlock(blockPtr, readers.last());
                }
            }

            if (!read)
            {
                FatalIOErrorInFunction(nuclearData)
                    << "Keyword " << key << " would be ignored: the "
                    << blockKeyword << " block defines the reactivity terms "
                    << flatOutput(readers) << " that it gives. Give each term"
                    << " either in the block or with the flat keywords"
                    << exit(FatalIOError);
            }
        }
    }
}


void Foam::neutronicsModels::pointKineticsFeedback::addFlatKeywordTerms
(
    const dictionary& nuclearData,
    const dictionary& neutronicsProperties,
    const word& fluidRegionName
)
{
    // Without the block the coefficients stay mandatory (get): a missing
    // one is reported in nuclearData. With the block they are optional (0)
    // and the terms that the block defines are left out
    const dictionary* blockPtr(nuclearData.findDict(blockKeyword));

    const auto coefficient = [&nuclearData, blockPtr](const word& key)
    {
        return
            blockPtr
          ? nuclearData.getOrDefault<scalar>(key, 0)
          : nuclearData.get<scalar>(key);
    };

    // The block equivalent to the flat keywords, printed with the debug
    // switch of reactivityFeedback
    dictionary equivalent;

    const auto add = [this, &equivalent]
    (
        const word& name,
        const dictionary& dict
    )
    {
        addTerm(name, dict);

        if (reactivityFeedback::debug)
        {
            equivalent.add(name, dict);
        }
    };

    // The terms in the order of the table, each from the keywords that
    // the table gives
    for (const flatTerm& flat : flatTerms())
    {
        if (inBlock(blockPtr, flat.name))
        {
            continue;
        }

        const wordList& keys(flat.keywords);

        dictionary dict(termDict(nuclearData, flat.name, flat.type));

        if (flat.type == timeProfileReactivity::typeName)
        {
            // External reactivity, first in the sum; boron reactivity,
            // last
            copyTimeProfile(nuclearData, keys[0], dict);
        }
        else if (flat.type == dopplerFeedback::typeName)
        {
            // Doppler, on the fuel temperature: logarithmic law for a fast
            // spectrum, square root otherwise. With the block and without
            // its coefficient the term is 0 and fastNeutrons is not needed
            // (default true, as for the cross-sections)
            const bool fastNeutrons
            (
                blockPtr && !nuclearData.found(keys[0])
              ? neutronicsProperties.getOrDefault<bool>("fastNeutrons", true)
              : neutronicsProperties.get<bool>("fastNeutrons")
            );

            dict.add("field", word("TFuel"));
            copyZones(nuclearData, keys[1], dict);
            addValue(dict, "coefficient", coefficient(keys[0]));
            dict.add("law", word(fastNeutrons ? "log" : "sqrt"));
            // Same field and zones as the flat TFuel term: same reference,
            // also when the block defines TFuel, so that a reactorState
            // written with the flat keywords keeps its Doppler reference. A
            // TFuel term of the block on another field or other zones stops
            // in checkTerms()
            dict.add("referenceKey", word("TFuelRef"));
        }
        else if (flat.type == linearFieldFeedback::typeName)
        {
            // Linear terms, on the field of the name of the term
            dict.add("field", flat.name);
            copyZones(nuclearData, keys[1], dict);
            addValue(dict, "coefficient", coefficient(keys[0]));
        }
        else if (flat.type == drivelineFeedback::typeName)
        {
            // Control-rod driveline, on the structure temperature
            dict.add("field", word("TStruct"));
            copyZones(nuclearData, keys[2], dict);
            addValue(dict, "expansionCoefficient", coefficient(keys[0]));
            // The map is read under its own keyword first, so that the
            // error for a malformed map names the keyword and the file of
            // the input
            (void)nuclearData.getOrDefault<List<Pair<scalar>>>
            (
                keys[1],
                List<Pair<scalar>>()
            );
            copyEntry(nuclearData, keys[1], dict, "reactivityMap");
            dict.add("referenceKey", word("TDrivelineRef"));
        }
        else if (flat.type == GEMFeedback::typeName)
        {
            // Gas expansion modules: active with at least two pairs in the
            // map
            copyEntry(nuclearData, keys[0], dict, "reactivityMap");

            const List<Pair<scalar>> GEMReactivityMap
            (
                nuclearData.getOrDefault<List<Pair<scalar>>>
                (
                    keys[0],
                    List<Pair<scalar>>()
                )
            );
            if (GEMReactivityMap.size() > 1)
            {
                addValue
                (
                    dict,
                    "sodiumLevelRef",
                    nuclearData.get<scalar>(keys[1])
                );
                // fluidRegionName of nuclearData, else of
                // neutronicsProperties, read by the solver
                dict.add("fluidRegion", fluidRegionName);
                dict.add("flowFaceZone", nuclearData.get<word>(keys[2]));

                // Checked here, so that the message names the flat keyword
                if (!GEMFeedback::descendingLevels(GEMReactivityMap))
                {
                    FatalErrorInFunction
                        << keys[0] << " should be indexed by descending "
                        << "sodium level values!" << exit(FatalError);
                }
            }
        }

        add(flat.name, dict);
    }

    if (reactivityFeedback::debug)
    {
        Info<< "Point kinetics: the flat feedback keywords of nuclearData"
            << " as a " << blockKeyword << " block (with the block, the"
            << " terms given flat are left out)" << nl;

        // 17 significant digits, whatever writePrecision is: the block
        // copied from the log gives the values of the flat keywords
        OSstream& os(Info.stream());
        const int precision(os.precision(17));
        equivalent.writeEntry(blockKeyword, os);
        os.precision(precision);
        Info<< endl;
    }
}


void Foam::neutronicsModels::pointKineticsFeedback::checkTerms
(
    const dictionary& block
) const
{
    // Mark after the name of a term in the messages when the flat keywords
    // built it (every term that the block does not define)
    const auto flatMark = [&block](const reactivityFeedback& t)
    {
        return
            block.found(t.name(), keyType::LITERAL)
          ? ""
          : " (from the flat keywords of nuclearData)";
    };

    // Terms that share a reference key: a restart reads one value for all.
    // The zones are compared as sets, as the masks they give
    forAll(terms_, i)
    {
        const fieldAverageFeedback* ti(isA<fieldAverageFeedback>(terms_[i]));

        for (label j = i + 1; ti && j < terms_.size(); ++j)
        {
            const fieldAverageFeedback* tj
            (
                isA<fieldAverageFeedback>(terms_[j])
            );

            if
            (
                tj
             && tj->referenceKey() == ti->referenceKey()
             && (
                    tj->field().name() != ti->field().name()
                 || wordHashSet(tj->zones()) != wordHashSet(ti->zones())
                )
            )
            {
                FatalIOErrorInFunction(block)
                    << "The reactivity terms " << ti->name() << flatMark(*ti)
                    << " and " << tj->name() << flatMark(*tj)
                    << " share the reference "
                    << ti->referenceKey() << " of reactorState, but "
                    << ti->name() << " averages " << ti->field().name()
                    << " over the zones " << flatOutput(ti->zones())
                    << " and " << tj->name() << " averages "
                    << tj->field().name() << " over the zones "
                    << flatOutput(tj->zones()) << " (all cells if empty):"
                    << " give one of them another referenceKey"
                    << exit(FatalIOError);
            }
        }
    }

    // One active GEM term: its reference flow is kept as GEMReferencePhi
    wordList GEMTerms;
    for (const reactivityFeedback& t : terms_)
    {
        const GEMFeedback* GEM(isA<GEMFeedback>(t));

        if (GEM && GEM->active())
        {
            GEMTerms.push_back(t.name());
        }
    }

    if (GEMTerms.size() > 1)
    {
        FatalIOErrorInFunction(block)
            << "More than one active GEM reactivity term: "
            << flatOutput(GEMTerms) << ". The reference flow of a restart is"
            << " kept for one term only (GEMReferencePhi of reactorState)"
            << exit(FatalIOError);
    }
}


const Foam::neutronicsModels::reactivityFeedback&
Foam::neutronicsModels::pointKineticsFeedback::term(const word& name) const
{
    for (const reactivityFeedback& t : terms_)
    {
        if (t.name() == name)
        {
            return t;
        }
    }

    FatalErrorInFunction
        << "No reactivity term " << name << " in point kinetics"
        << exit(FatalError);

    return terms_.first();
}


Foam::label Foam::neutronicsModels::pointKineticsFeedback::maskIndex
(
    const wordList& zones
)
{
    forAll(maskZones_, maski)
    {
        if (maskZones_[maski] == zones)
        {
            return maski;
        }
    }

    const label maski(maskZones_.size());

    // The cells now, so that an unknown zone stops the run when the term
    // is built
    maskCells_.push_back(zoneCells(mesh_, zones));
    maskZones_.push_back(zones);
    maskWeights_.push_back(scalarField());
    weightsValid_ = false;

    return maski;
}


Foam::scalarList
Foam::neutronicsModels::pointKineticsFeedback::setWeights()
{
    const scalarField& phi = oneGroupFlux_.primitiveField();
    const scalarField& V = mesh_.V();

    scalarList integrals(maskZones_.size(), Zero);

    forAll(maskZones_, maski)
    {
        const labelList& cells = maskCells_[maski];
        scalarField& w = maskWeights_[maski];

        w.resize_nocopy(cells.size());

        forAll(cells, i)
        {
            const label celli = cells[i];
            w[i] = sqr(phi[celli])*V[celli];
        }

        integrals[maski] = sum(w);
    }

    // One reduction for all the masks
    if (integrals.size())
    {
        reduce
        (
            integrals.data(),
            integrals.size(),
            sumOp<scalar>(),
            UPstream::msgType()
        );
    }

    return integrals;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::pointKineticsFeedback::pointKineticsFeedback
(
    const fvMesh& mesh,
    const volScalarField& oneGroupFlux,
    const dictionary& nuclearData,
    const dictionary& neutronicsProperties,
    const word& fluidRegionName,
    const dictionary& reactorState,
    const bool restart
)
:
    mesh_(mesh),
    oneGroupFlux_(oneGroupFlux),
    reactorState_(reactorState),
    restart_(restart),
    maskZones_(),
    maskCells_(),
    maskWeights_(),
    weightsValid_(false),
    averageFields_(),
    averageMasks_(),
    averages_(),
    terms_(),
    referencesSet_(false)
{
    checkFlatKeywords(nuclearData);
    addFlatKeywordTerms(nuclearData, neutronicsProperties, fluidRegionName);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::neutronicsModels::pointKineticsFeedback::addBlockTerms
(
    const dictionary& nuclearData
)
{
    const dictionary* blockPtr(nuclearData.findDict(blockKeyword));

    if (!blockPtr)
    {
        return;
    }

    for (const entry& e : *blockPtr)
    {
        const dictionary* dictPtr(e.dictPtr());

        if (!dictPtr || e.keyword().isPattern())
        {
            FatalIOErrorInFunction(*blockPtr)
                << "Entry " << e.keyword() << " of " << blockKeyword
                << ": each reactivity term is a sub-dictionary named after"
                << " the term, with its type and keywords"
                << exit(FatalIOError);
        }

        const word name(e.keyword());
        const word type(dictPtr->get<word>("type"));

        // A term named as a term of the flat keywords is printed on its log
        // lines, which depend on its type
        for (const flatTerm& flat : flatTerms())
        {
            if (flat.name == name && flat.type != type)
            {
                FatalIOErrorInFunction(*dictPtr)
                    << "The reactivity term " << name << " must have type "
                    << flat.type << ", the type of the term of"
                    << " this name built from the flat keywords, or another"
                    << " name" << exit(FatalIOError);
            }
        }

        // The terms with flat names keep the log of the flat keywords
        if (!isFlatTerm(name))
        {
            Info<< "Selecting reactivity term " << name << " of type "
                << type << endl;
        }

        addTerm(name, *dictPtr);
    }

    checkTerms(*blockPtr);
}


Foam::label Foam::neutronicsModels::pointKineticsFeedback::averageIndex
(
    const volScalarField& field,
    const wordList& zones
)
{
    const label maski(maskIndex(zones));

    forAll(averageFields_, averagei)
    {
        if
        (
            &averageFields_[averagei] == &field
         && averageMasks_[averagei] == maski
        )
        {
            return averagei;
        }
    }

    const label averagei(averageFields_.size());

    averageFields_.push_back(&field);
    averageMasks_.push_back(maski);
    averages_.push_back(0.0);

    return averagei;
}


void Foam::neutronicsModels::pointKineticsFeedback::correct()
{
    // Weights of the averages: square of oneGroupFlux times cell volume,
    // normalised over each mask. The flux shape is that of the first solve
    // (this solver only rescales oneGroupFlux); the cell volumes change when
    // the mesh moves (deformMesh() of the base class solver can move it at
    // every sweep; moving() stays true after the first motion), the cells
    // of the zones after a change of topology
    if (!weightsValid_ || mesh_.changing())
    {
        if (mesh_.topoChanging())
        {
            forAll(maskZones_, maski)
            {
                maskCells_[maski] = zoneCells(mesh_, maskZones_[maski]);
            }
        }

        const scalarList integrals(setWeights());

        forAll(maskZones_, maski)
        {
            // The averages over the mask divide by its integral (reduced,
            // so that all processors stop together)
            if (integrals[maski] <= 0)
            {
                DynamicList<word> termNames;
                for (const reactivityFeedback& t : terms_)
                {
                    const fieldAverageFeedback* avgPtr
                    (
                        dynamic_cast<const fieldAverageFeedback*>(&t)
                    );

                    if (avgPtr && avgPtr->zones() == maskZones_[maski])
                    {
                        termNames.append(t.name());
                    }
                }

                FatalErrorInFunction
                    << "oneGroupFlux is 0 in every cell of ";
                if (maskZones_[maski].empty())
                {
                    FatalError<< "region " << mesh_.name();
                }
                else
                {
                    FatalError
                        << "the cell zones " << flatOutput(maskZones_[maski])
                        << " of region " << mesh_.name();
                }
                FatalError
                    << ". The averages of the reactivity terms "
                    << flatOutput(termNames)
                    << " over these zones are weighted with the square of"
                    << " oneGroupFlux, so they are undefined (0/0). Give these"
                    << " zones a non-zero flux (initialOneGroupFluxByZone of"
                    << " nuclearData, or the flux<g> files of the start time),"
                    << " or average the terms over other zones"
                    << exit(FatalError);
            }

            maskWeights_[maski] /= integrals[maski];
        }

        weightsValid_ = true;
    }

    // One weighted sum per average over the cells of its mask, and one
    // reduction for all of them
    forAll(averageFields_, averagei)
    {
        const scalarField& x = averageFields_[averagei].primitiveField();
        const label maski(averageMasks_[averagei]);
        const labelList& cells = maskCells_[maski];
        const scalarField& w = maskWeights_[maski];

        scalar s = 0;
        forAll(cells, i)
        {
            s += w[i]*x[cells[i]];
        }
        averages_[averagei] = s;
    }

    if (averages_.size())
    {
        reduce
        (
            averages_.data(),
            averages_.size(),
            sumOp<scalar>(),
            UPstream::msgType()
        );
    }

    for (reactivityFeedback& t : terms_)
    {
        t.correct();
    }
}


void Foam::neutronicsModels::pointKineticsFeedback::setReferences
(
    dictionary& reactorState
)
{
    referencesSet_ = true;

    // Every reference is read before any is set: the terms that share an
    // entry (Doppler and TFuel: TFuelRef) take the same value, not one read
    // back from reactorState, which dictionary::set rounds to writePrecision
    for (reactivityFeedback& t : terms_)
    {
        t.readReference(reactorState);
    }

    for (const reactivityFeedback& t : terms_)
    {
        t.writeReference(reactorState);
    }
}


Foam::scalar Foam::neutronicsModels::pointKineticsFeedback::reactivity
(
    const scalar precEquilibriumReactivity
)
{
    // Summed from left to right, as the single expression it replaces
    scalar rho(precEquilibriumReactivity);

    for (reactivityFeedback& t : terms_)
    {
        rho += t.evaluate();
    }

    return rho;
}


void Foam::neutronicsModels::pointKineticsFeedback::writeRestartState
(
    dictionary& reactorState
) const
{
    for (const reactivityFeedback& t : terms_)
    {
        t.writeRestartState(reactorState);
    }
}


void Foam::neutronicsModels::pointKineticsFeedback::printReactivities() const
{
    // One line per term of the flat keywords except GEM (printStates()),
    // flushed after the last
    for (const flatTerm& flat : flatTerms())
    {
        if (*flat.label)
        {
            Info<< "    -> " << paddedLabel(flat.label).c_str() << "= "
                << (term(flat.name).reactivity()*1e5) << " pcm" << nl;
        }
    }
    Info<< flush;

    // Terms of the block with names of their own. The format keeps the name
    // apart from "-> " and " = ", which the parsers of the lines above match
    for (const reactivityFeedback& t : terms_)
    {
        if (!isFlatTerm(t.name()))
        {
            Info<< "    -> term " << t.name() << ": "
                << (t.reactivity()*1e5) << " pcm";
            t.writeState(Info);
            Info<< endl;
        }
    }
}


void Foam::neutronicsModels::pointKineticsFeedback::printStates() const
{
    const GEMFeedback& GEM(term<GEMFeedback>("GEM"));
    const drivelineFeedback& driveline
    (
        term<drivelineFeedback>("driveline")
    );

    if (GEM.active())
    {
        Info<< "    -> " << paddedLabel("GEM").c_str() << "= "
            << (GEM.reactivity()*1e5) << " pcm" << endl;
    }

    // Averages of the linear terms, then the driveline line, which
    // flushes
    for (const flatTerm& flat : flatTerms())
    {
        if (*flat.unit)
        {
            Info<< "    " << flat.name << " = "
                << term<fieldAverageFeedback>(flat.name).average() << " "
                << flat.unit << nl;
        }
    }

    Info<< "    driveline (T, exp) = " << driveline.average() << " K, "
        << driveline.expansion() << " m"
        << endl;

    if (GEM.active())
    {
        Info<< "    GEMSodiumLevel = " << GEM.level() << " m" << endl;
    }
}


// ************************************************************************* //
