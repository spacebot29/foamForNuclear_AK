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
#include "Pair.H"
#include "Tuple2.H"
#include "primitiveEntry.H"
#include "fvc.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

//- Keyword of the block of nuclearData that gives the reactivity terms
const char* const blockKeyword = "reactivityFeedback";


//- The terms of the flat keywords in summation order: their name and type,
//  and the keywords of nuclearData that they read (fuelFeedbackZones and
//  coolFeedbackZones are read by more than one term)
const Foam::List<Foam::Tuple2<Foam::Pair<Foam::word>, Foam::wordList>>&
flatTerms()
{
    using namespace Foam;

    static const List<Tuple2<Pair<word>, wordList>> terms
    ({
        {
            {"externalReactivity", "timeProfileReactivity"},
            {"externalReactivityTimeProfile"}
        },
        {
            {"Doppler", "dopplerFeedback"},
            {"feedbackCoeffDoppler", "fuelFeedbackZones"}
        },
        {
            {"TFuel", "linearFieldFeedback"},
            {"feedbackCoeffTFuel", "fuelFeedbackZones"}
        },
        {
            {"TClad", "linearFieldFeedback"},
            {"feedbackCoeffTClad", "fuelFeedbackZones"}
        },
        {
            {"TCool", "linearFieldFeedback"},
            {"feedbackCoeffTCool", "coolFeedbackZones"}
        },
        {
            {"rhoCool", "linearFieldFeedback"},
            {"feedbackCoeffRhoCool", "coolFeedbackZones"}
        },
        {
            {"TStruct", "linearFieldFeedback"},
            {"feedbackCoeffTStruct", "structFeedbackZones"}
        },
        {
            {"TStructMech", "linearFieldFeedback"},
            {"feedbackCoeffTStructMech", "structMechFeedbackZones"}
        },
        {
            {"driveline", "drivelineFeedback"},
            {
                "absoluteDrivelineExpansionCoeff",
                "controlRodReactivityMap",
                "drivelineFeedbackZones"
            }
        },
        {
            {"GEM", "GEMFeedback"},
            {"GEMReactivityMap", "GEMSodiumLevelRef", "GEMFlowFaceZone"}
        },
        {
            {"boronReactivity", "timeProfileReactivity"},
            {"boronReactivityTimeProfile"}
        }
    });

    return terms;
}


//- True if name is the name of a term of the flat keywords
bool isFlatTerm(const Foam::word& name)
{
    for (const auto& flat : flatTerms())
    {
        if (flat.first().first() == name)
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
    for (const auto& flat : flatTerms())
    {
        for (const word& key : flat.second())
        {
            if (!nuclearData.found(key))
            {
                continue;
            }

            wordList readers;
            bool read(false);
            for (const auto& other : flatTerms())
            {
                if (other.second().found(key))
                {
                    readers.push_back(other.first().first());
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
    const dictionary& neutronicsProperties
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

    // External reactivity, first in the sum
    if (!inBlock(blockPtr, "externalReactivity"))
    {
        dictionary dict
        (
            termDict
            (
                nuclearData,
                "externalReactivity",
                timeProfileReactivity::typeName
            )
        );
        copyTimeProfile(nuclearData, "externalReactivityTimeProfile", dict);
        add("externalReactivity", dict);
    }

    // Doppler, on the fuel temperature: logarithmic law for a fast
    // spectrum, square root otherwise. With the block and without its
    // coefficient the term is 0 and fastNeutrons is not needed (default
    // true, as for the cross-sections)
    if (!inBlock(blockPtr, "Doppler"))
    {
        const bool fastNeutrons
        (
            blockPtr && !nuclearData.found("feedbackCoeffDoppler")
          ? neutronicsProperties.getOrDefault<bool>("fastNeutrons", true)
          : neutronicsProperties.get<bool>("fastNeutrons")
        );

        dictionary dict
        (
            termDict(nuclearData, "Doppler", dopplerFeedback::typeName)
        );
        dict.add("field", word("TFuel"));
        copyZones(nuclearData, "fuelFeedbackZones", dict);
        addValue(dict, "coefficient", coefficient("feedbackCoeffDoppler"));
        dict.add("law", word(fastNeutrons ? "log" : "sqrt"));
        // Same field and zones as the flat TFuel term: same reference, also
        // when the block defines TFuel, so that a reactorState written with
        // the flat keywords keeps its Doppler reference. A TFuel term of the
        // block on another field or other zones stops in checkTerms()
        dict.add("referenceKey", word("TFuelRef"));
        add("Doppler", dict);
    }

    // Linear terms: name (and field), coefficient, zones
    const List<Tuple2<word, Pair<word>>> linearTerms
    ({
        {"TFuel", {"feedbackCoeffTFuel", "fuelFeedbackZones"}},
        {"TClad", {"feedbackCoeffTClad", "fuelFeedbackZones"}},
        {"TCool", {"feedbackCoeffTCool", "coolFeedbackZones"}},
        {"rhoCool", {"feedbackCoeffRhoCool", "coolFeedbackZones"}},
        {"TStruct", {"feedbackCoeffTStruct", "structFeedbackZones"}},
        {
            "TStructMech",
            {"feedbackCoeffTStructMech", "structMechFeedbackZones"}
        }
    });

    for (const Tuple2<word, Pair<word>>& linear : linearTerms)
    {
        const word& name(linear.first());

        if (inBlock(blockPtr, name))
        {
            continue;
        }

        dictionary dict
        (
            termDict(nuclearData, name, linearFieldFeedback::typeName)
        );
        dict.add("field", name);
        copyZones(nuclearData, linear.second().second(), dict);
        addValue(dict, "coefficient", coefficient(linear.second().first()));
        add(name, dict);
    }

    // Control-rod driveline, on the structure temperature
    if (!inBlock(blockPtr, "driveline"))
    {
        dictionary dict
        (
            termDict(nuclearData, "driveline", drivelineFeedback::typeName)
        );
        dict.add("field", word("TStruct"));
        copyZones(nuclearData, "drivelineFeedbackZones", dict);
        addValue
        (
            dict,
            "expansionCoefficient",
            coefficient("absoluteDrivelineExpansionCoeff")
        );
        // The map is read under its own keyword first, so that the error
        // for a malformed map names the keyword and the file of the input
        (void)nuclearData.getOrDefault<List<Pair<scalar>>>
        (
            "controlRodReactivityMap",
            List<Pair<scalar>>()
        );
        copyEntry
        (
            nuclearData,
            "controlRodReactivityMap",
            dict,
            "reactivityMap"
        );
        dict.add("referenceKey", word("TDrivelineRef"));
        add("driveline", dict);
    }

    // Gas expansion modules: active with at least two pairs in the map
    if (!inBlock(blockPtr, "GEM"))
    {
        dictionary dict
        (
            termDict(nuclearData, "GEM", GEMFeedback::typeName)
        );
        copyEntry(nuclearData, "GEMReactivityMap", dict, "reactivityMap");

        const List<Pair<scalar>> GEMReactivityMap
        (
            nuclearData.getOrDefault<List<Pair<scalar>>>
            (
                "GEMReactivityMap",
                List<Pair<scalar>>()
            )
        );
        if (GEMReactivityMap.size() > 1)
        {
            addValue
            (
                dict,
                "sodiumLevelRef",
                nuclearData.get<scalar>("GEMSodiumLevelRef")
            );
            // fluidRegionName is read only with GEM, before GEMFlowFaceZone
            // (older versions read both at the first GEM solve, in this
            // order)
            dict.add
            (
                "fluidRegion",
                neutronicsProperties.getOrDefault<word>
                (
                    "fluidRegionName",
                    "fluidRegion"
                )
            );
            dict.add
            (
                "flowFaceZone",
                nuclearData.get<word>("GEMFlowFaceZone")
            );

            // Checked here, so that the message names the flat keyword
            if (!GEMFeedback::descendingLevels(GEMReactivityMap))
            {
                FatalErrorInFunction
                    << "GEMReactivityMap should be indexed by descending "
                    << "sodium level values!" << exit(FatalError);
            }
        }
        add("GEM", dict);
    }

    // Boron reactivity, last in the sum
    if (!inBlock(blockPtr, "boronReactivity"))
    {
        dictionary dict
        (
            termDict
            (
                nuclearData,
                "boronReactivity",
                timeProfileReactivity::typeName
            )
        );
        copyTimeProfile(nuclearData, "boronReactivityTimeProfile", dict);
        add("boronReactivity", dict);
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

    // One active GEM term: its reference flow is kept as GEMReferenceFlow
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
            << " kept for one term only (GEMReferenceFlow of reactorState)"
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


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::pointKineticsFeedback::pointKineticsFeedback
(
    const fvMesh& mesh,
    const volScalarField& oneGroupFlux,
    const dictionary& nuclearData,
    const dictionary& neutronicsProperties,
    const dictionary& reactorState,
    const bool restart
)
:
    mesh_(mesh),
    oneGroupFlux_(oneGroupFlux),
    reactorState_(reactorState),
    restart_(restart),
    maskZones_(),
    masks_(),
    maskWeights_(),
    terms_(),
    referencesSet_(false)
{
    checkFlatKeywords(nuclearData);
    addFlatKeywordTerms(nuclearData, neutronicsProperties);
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
        for (const auto& flat : flatTerms())
        {
            if (flat.first().first() == name && flat.first().second() != type)
            {
                FatalIOErrorInFunction(*dictPtr)
                    << "The reactivity term " << name << " must have type "
                    << flat.first().second() << ", the type of the term of"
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

    const label maski(masks_.size());

    masks_.push_back
    (
        new volScalarField
        (
            IOobject
            (
                "pointKinetics.feedbackMask" + Foam::name(maski),
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar("", dimless, 0)
        )
    );
    volScalarField& mask(masks_[maski]);

    if (zones.size() == 0)
    {
        forAll(mask, i)
        {
            mask[i] = 1.0;
        }
    }
    else
    {
        forAll(zones, i)
        {
            const word& zoneName(zones[i]);
            labelList zoneCells(mesh_.cellZones()[zoneName]);
            forAll(zoneCells, j)
            {
                const label celli(zoneCells[j]);
                mask[celli] = 1.0;
            }
        }
    }

    maskZones_.push_back(zones);
    maskWeights_.push_back(0.0);

    return maski;
}


Foam::scalar Foam::neutronicsModels::pointKineticsFeedback::weightedAverage
(
    const volScalarField& weight,
    const volScalarField& field,
    const label maski
) const
{
    return
        fvc::domainIntegrate(weight*field*masks_[maski]).value()
       /maskWeights_[maski];
}


void Foam::neutronicsModels::pointKineticsFeedback::correct()
{
    // Create field for weighting. This is currently done on the
    // oneGroupFlux, rather than on the energy-dependent adjoint. It will be
    // changed in the future
    const volScalarField weight(sqr(oneGroupFlux_));

    forAll(masks_, maski)
    {
        maskWeights_[maski] =
            fvc::domainIntegrate(weight*masks_[maski]).value();
    }

    for (reactivityFeedback& t : terms_)
    {
        t.correct(weight);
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
    Info<< "    -> extReactivity  = "
        << (term("externalReactivity").reactivity()*1e5) << " pcm" << nl
        << "    -> Doppler (fast) = "
        << (term("Doppler").reactivity()*1e5) << " pcm" << nl
        << "    -> TFuel          = "
        << (term("TFuel").reactivity()*1e5) << " pcm" << nl
        << "    -> TClad          = "
        << (term("TClad").reactivity()*1e5) << " pcm" << nl
        << "    -> TCool          = "
        << (term("TCool").reactivity()*1e5) << " pcm" << nl
        << "    -> rhoCool        = "
        << (term("rhoCool").reactivity()*1e5) << " pcm" << nl
        << "    -> TStruct        = "
        << (term("TStruct").reactivity()*1e5) << " pcm" << nl
        << "    -> TStructMech    = "
        << (term("TStructMech").reactivity()*1e5) << " pcm" << nl
        << "    -> driveline      = "
        << (term("driveline").reactivity()*1e5) << " pcm" << nl
        << "    -> Boron          = "
        << (term("boronReactivity").reactivity()*1e5) << " pcm"
        << endl;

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
        Info<< "    -> GEM            = " << (GEM.reactivity()*1e5)
            << " pcm" << endl;
    }

    Info<< "    TFuel = "
        << term<fieldAverageFeedback>("TFuel").average() << " K" << nl
        << "    TClad = "
        << term<fieldAverageFeedback>("TClad").average() << " K" << nl
        << "    TCool = "
        << term<fieldAverageFeedback>("TCool").average() << " K" << nl
        << "    rhoCool = "
        << term<fieldAverageFeedback>("rhoCool").average() << " kg/m3" << nl
        << "    TStruct = "
        << term<fieldAverageFeedback>("TStruct").average() << " K" << nl
        << "    TStructMech = "
        << term<fieldAverageFeedback>("TStructMech").average() << " K" << nl
        << "    driveline (T, exp) = " << driveline.average() << " K, "
        << driveline.expansion() << " m"
        << endl;

    if (GEM.active())
    {
        Info<< "    GEMSodiumLevel = " << GEM.level() << " m" << endl;
    }
}


// ************************************************************************* //
