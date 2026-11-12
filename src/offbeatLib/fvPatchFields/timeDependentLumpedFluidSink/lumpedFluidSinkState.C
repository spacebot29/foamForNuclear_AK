/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Description
    lumpedFluidSinkState function object, see the .H. At each write, the
    boundary patches of the temperature field are searched for the first one
    carrying a timeDependentLumpedFluidSink BC, directly or inside a
    timeSequence wrapper, and one line with the active, first and last sink
    stages is written. The function object only reads the BC state; it
    changes nothing.

\*---------------------------------------------------------------------------*/

#include "lumpedFluidSinkState.H"
#include "timeDependentLumpedFluidSinkFvPatchScalarField.H"
#include "timeSequenceFvPatchScalarField.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

#include <limits>   // std::numeric_limits, used for nan

// * * * * * * * * * * * * * * * * Static Data * * * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(lumpedFluidSinkState, 0);

    addToRunTimeSelectionTable
    (
        functionObject,
        lumpedFluidSinkState,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * Local helpers  * * * * * * * * * * * * * * * //

namespace
{
    using namespace Foam;

    // "Not a number": written when a value does not exist (e.g. the
    // pressure of a gas-mode sink). Python and numpy read it as nan.
    const scalar NaN = std::numeric_limits<scalar>::quiet_NaN();

    // A read-only view on ONE sink BC (nullptr: no sink BC).
    struct SinkView
    {
        const timeDependentLumpedFluidSinkFvPatchScalarField* fluid = nullptr;

        // true if this view points to a sink BC
        bool valid() const { return fluid != nullptr; }

        // Lumped fluid temperature [K]
        scalar Tfluid() const
        {
            if (fluid) return fluid->Tgas();
            return NaN;
        }

        // Lumped crucible temperature [K]
        scalar Tcrucible() const
        {
            if (fluid) return fluid->Tcrucible();
            return NaN;
        }

        // Liquid pressure [Pa]: only in liquid mode
        scalar p() const
        {
            return (fluid && fluid->isLiquid()) ? fluid->fluidPressure() : NaN;
        }

        // Saturation temperature [K] at p (IAPWS-IF97 Eq. 31), computed by
        // the BC; the BC returns -1 when it is not defined.
        scalar Tsat() const
        {
            if (!(fluid && fluid->isLiquid())) return NaN;
            const scalar T = fluid->saturationTemperature();
            return (T > 0) ? T : NaN;
        }
        // Convective coefficients used at the last lumped step [W/m2/K]
        scalar hRod() const
        {
            return fluid ? fluid->hRodFluid() : NaN;
        }
        scalar hWall() const
        {
            return fluid ? fluid->hFluidWall() : NaN;
        }
        // Emissivity used at the last lumped step [-]
        scalar eps() const
        {
            return fluid ? fluid->emissivityNow() : NaN;
        }
    };

    // The sink BCs reachable from a patch field. A timeSequence wrapper
    // exposes its first and last sink stages; a directly applied BC is
    // returned as both, since it is active at all times.
    struct SinkPair
    {
        SinkView before;
        SinkView after;

        //- true if the BC sits inside a timeSequence wrapper
        bool wrapped = false;

        //- the child used at the current time (invalid view if that child
        //  is not a sink BC) and the active branch: stage index
        //  (timeSequence), 2 no wrapper
        SinkView active;
        label activeBranch = 2;

        bool valid() const { return before.valid() || after.valid(); }
    };

    // Build a SinkView from a patch field
    SinkView asSink(const fvPatchScalarField* pf)
    {
        SinkView v;
        if (!pf) return v;
        if (isA<timeDependentLumpedFluidSinkFvPatchScalarField>(*pf))
        {
            v.fluid = &refCast<const timeDependentLumpedFluidSinkFvPatchScalarField>(*pf);
        }
        return v;
    }

    // t: current time, used to pick the active child
    SinkPair findSinks(const fvPatchScalarField& pf, const scalar t)
    {
        SinkPair out;

        // Directly applied: the same object is both children.
        const SinkView direct = asSink(&pf);
        if (direct.valid())
        {
            out.before = direct;
            out.after  = direct;
            out.active = direct;
            out.activeBranch = 2;
            return out;
        }

        // Inside a timeSequence wrapper: first and last stages that are sink
        // BCs, and the active stage.
        if (isA<timeSequenceFvPatchScalarField>(pf))
        {
            const timeSequenceFvPatchScalarField& ts =
                refCast<const timeSequenceFvPatchScalarField>(pf);
            for (label k = 0; k < ts.nStages(); ++k)
            {
                const SinkView v = asSink(ts.stagePtr(k));
                if (!v.valid()) continue;
                if (!out.before.valid()) out.before = v;
                out.after = v;
            }
            const label k = ts.activeIndex();
            out.active       = asSink(ts.stagePtr(k));
            out.activeBranch = k;
            out.wrapped      = true;
        }
        return out;
    }

    // Write the four columns of one child: Tfluid, Tcrucible, p, Tsat.
    void writeChild(Ostream& os, const SinkView& v)
    {
        os  << token::TAB << v.Tfluid()
            << token::TAB << v.Tcrucible()
            << token::TAB << v.p()
            << token::TAB << v.Tsat();
    }

    // Write the two h columns of one child: h_r, h_c.
    void writeChildHTC(Ostream& os, const SinkView& v)
    {
        os  << token::TAB << v.hRod()
            << token::TAB << v.hWall();
    }

    // Write the emissivity column of one child.
    void writeChildEps(Ostream& os, const SinkView& v)
    {
        os  << token::TAB << v.eps();
    }
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::functionObjects::lumpedFluidSinkState::writeFileHeader
(
    Ostream& os
)
{
    // Header and column names
    writeHeader(os, "Lumped sink state (timeDependentLumpedFluidSink BC)");
    writeHeader
    (
        os,
        "activeBranch: index of the active stage (timeSequence), 2 no wrapper; "
        "before/after = first/last sink stage, "
        "active = nan when the active stage is not a sink BC. "
        "p and Tsat only in liquid mode, else nan."
    );
    writeCommented(os, "Time");
    writeTabbed(os, "activeBranch");
    const char* groups[3] = {"active", "before", "after"};
    for (const char* g : groups)
    {
        writeTabbed(os, string("Tfluid_")    + g + "[K]");
        writeTabbed(os, string("Tcrucible_") + g + "[K]");
        writeTabbed(os, string("p_")         + g + "[Pa]");
        writeTabbed(os, string("Tsat_")      + g + "[K]");
    }
    // h columns
    for (const char* g : groups)
    {
        writeTabbed(os, string("hRod_")  + g + "[W/m2/K]");
        writeTabbed(os, string("hWall_") + g + "[W/m2/K]");
    }
    // emissivity columns, after the h columns
    for (const char* g : groups)
    {
        writeTabbed(os, string("eps_") + g + "[-]");
    }
    os  << endl;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::lumpedFluidSinkState::lumpedFluidSinkState
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    writeFile(mesh_, name, typeName, dict),
    fieldName_(dict.lookupOrDefault<word>("field", "T")),
    headerWritten_(false)
{
    read(dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::functionObjects::lumpedFluidSinkState::read
(
    const dictionary& dict
)
{
    fvMeshFunctionObject::read(dict);
    writeFile::read(dict);
    fieldName_ = dict.lookupOrDefault<word>("field", "T");
    return true;
}


bool Foam::functionObjects::lumpedFluidSinkState::execute()
{
    return true;
}


bool Foam::functionObjects::lumpedFluidSinkState::write()
{
    const volScalarField& T =
        mesh_.lookupObject<volScalarField>(fieldName_);

    // First patch carrying a sink BC (in "shared" mode all sink patches hold
    // the same lumped state, so the first one is enough).
    SinkPair sink;
    forAll(T.boundaryField(), patchi)
    {
        sink = findSinks(T.boundaryField()[patchi], mesh_.time().value());
        if (sink.valid())
        {
            break;
        }
    }

    // Only the master processor writes the file.
    if (!sink.valid() || !Pstream::master())
    {
        return true;
    }

    // Active child and branch chosen in findSinks()
    const SinkView& act = sink.active;
    const label activeBranch = sink.activeBranch;

    if (!headerWritten_)
    {
        writeFileHeader(file());
        headerWritten_ = true;
    }

    // One line: time, active branch, then 3 x 4 columns.
    writeCurrentTime(file());
    file() << token::TAB << activeBranch;
    writeChild(file(), act);
    writeChild(file(), sink.before);
    writeChild(file(), sink.after);
    // h_r, h_c of the active, before and after children
    writeChildHTC(file(), act);
    writeChildHTC(file(), sink.before);
    writeChildHTC(file(), sink.after);
    // emissivity of the active, before and after children
    writeChildEps(file(), act);
    writeChildEps(file(), sink.before);
    writeChildEps(file(), sink.after);
    file() << endl;

    return true;
}


// ************************************************************************* //
