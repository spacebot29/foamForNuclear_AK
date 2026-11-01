/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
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

#include "porousStructureCoupledTemperatureFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "fvMesh.H"
#include "FSPair.H"
#include "fluid.H"
#include "mapDistribute.H"
#include "flipOp.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::dictionary
Foam::porousStructureCoupledTemperatureFvPatchScalarField::samplingDict
(
    const dictionary& dict
)
{
    dictionary d(dict);

    if (!d.found("sampleMode"))
    {
        d.add
        (
            "sampleMode",
            mappedPatchBase::sampleModeNames_
            [
                mappedPatchBase::NEARESTONLYCELL
            ]
        );
    }

    if
    (
        !d.found("offsetMode")
     && !d.found("offset")
     && !d.found("offsets")
     && !d.found("distance")
    )
    {
        d.add("offset", vector::zero);
    }

    return d;
}


Foam::scalar
Foam::porousStructureCoupledTemperatureFvPatchScalarField::layerResistance()
const
{
    scalar R(0);
    forAll(thicknessLayers_, i)
    {
        R += thicknessLayers_[i]/kappaLayers_[i];
    }
    return R;
}


bool Foam::porousStructureCoupledTemperatureFvPatchScalarField::coolantReady()
const
{
    // The coolant may be constructed after this region: its fields are not
    // available before then (e.g. at the evaluation in the constructor of
    // the region of this patch)
    const Time& runTime = patch().boundaryMesh().mesh().time();

    bool ready = runTime.foundObject<fvMesh>(sampleRegion());

    if (ready)
    {
        const fvMesh& mesh = runTime.lookupObject<fvMesh>(sampleRegion());

        ready =
            mesh.foundObject<volScalarField>("volumetricArea.activeStructure")
         && !mesh.lookupClass<FSPair>().empty()
         && (
                structureModel_ == "fixedPower"
              ? (
                    mesh.foundObject<volScalarField>("powerDensity.fixedPower")
                 && mesh.foundObject<volScalarField>("alpha.powerModel")
                )
              : mesh.foundObject<volScalarField>("T.fixedTemperature")
            );
    }

    return returnReduceAnd(ready);
}


const Foam::fvMesh&
Foam::porousStructureCoupledTemperatureFvPatchScalarField::coolantMesh() const
{
    return refCast<const fvMesh>(sampleMesh());
}


void
Foam::porousStructureCoupledTemperatureFvPatchScalarField::coolantConductance
(
    scalarField& H,
    scalarField& HT
) const
{
    const fvMesh& mesh = coolantMesh();

    H.setSize(mesh.nCells());
    HT.setSize(mesh.nCells());
    H = 0;
    HT = 0;

    // One fluid-structure pair per phase; their htc include the contact
    // partition, as in the energy equations of onePhase and twoPhase
    for (const FSPair* pairPtr : mesh.lookupClass<FSPair>())
    {
        const FSPair& pair = *pairPtr;
        const scalarField& htc = pair.htc().primitiveField();
        const scalarField& T = pair.fluidRef().thermo().T().primitiveField();

        H += htc;
        HT += htc*T;
    }
}


Foam::tmp<Foam::scalarField>
Foam::porousStructureCoupledTemperatureFvPatchScalarField::coolantArea() const
{
    const fvMesh& mesh = coolantMesh();

    const volScalarField& iA =
        mesh.lookupObject<volScalarField>("volumetricArea.activeStructure");

    return iA.primitiveField()*mesh.V().field();
}


void Foam::porousStructureCoupledTemperatureFvPatchScalarField::reverseToCoolant
(
    scalarField& lst
) const
{
    // As mappedPatchBase::reverseDistribute for nearestCell: the sampled
    // items of nearestCell and nearestOnlyCell are the cells of the coolant
    (void)patch().boundaryMesh().mesh().tetBasePtIs();

    const mapDistribute& m = mappedPatchBase::map();

    mapDistributeBase::distribute
    (
        UPstream::defaultCommsType,
        m.schedule(),
        sampleMesh().nCells(),
        m.constructMap(),
        false,
        m.subMap(),
        false,
        lst,
        scalar(0),
        plusEqOp<scalar>(),
        flipOp(),
        UPstream::msgType(),
        getCommunicator()
    );
}


void Foam::porousStructureCoupledTemperatureFvPatchScalarField::mapCoolant()
{
    // Coolant side: conductance per wetted area of the structure, and the
    // area of the faces of this patch mapped to each cell
    scalarField H;
    scalarField HT;
    coolantConductance(H, HT);

    const scalarField Ac(coolantArea());

    scalarField Af(patch().magSf());
    reverseToCoolant(Af);

    // Conductance per area of this patch: H A_c/A_f, so that the heat of the
    // faces of a cell equals that of the wetted area of the coolant model
    // when they are at the temperature of the structure
    scalarField Hpatch(H.size(), 0);
    scalarField Tr(H.size(), 0);
    forAll(H, celli)
    {
        if (Af[celli] > VSMALL)
        {
            Hpatch[celli] = H[celli]*Ac[celli]/Af[celli];
        }
        if (H[celli] > VSMALL)
        {
            Tr[celli] = HT[celli]/H[celli];
        }
    }

    distribute(Hpatch);
    distribute(Tr);

    // Wall side
    const scalar R = layerResistance();

    h_.setSize(patch().size());
    Tref_.setSize(patch().size());

    const scalarField& Tp = *this;

    forAll(h_, facei)
    {
        if (Hpatch[facei] > VSMALL)
        {
            h_[facei] = 1/(1/Hpatch[facei] + R);
            Tref_[facei] = Tr[facei];
        }
        else
        {
            // No heat transfer in the coolant cell: adiabatic face
            h_[facei] = 0;
            Tref_[facei] = Tp[facei];
        }
    }
}


void Foam::porousStructureCoupledTemperatureFvPatchScalarField::updateCoolant()
{
    if (h_.size() != patch().size() || !coolantReady())
    {
        return;
    }

    const int oldTag = UPstream::incrMsgType();

    // Heat that leaves each face towards the coolant [W], and the faces
    // mapped to each coolant cell
    const scalarField& Tf = *this;
    scalarField Qf(h_*(Tf - Tref_)*patch().magSf());
    scalarField nf(patch().size(), 1.0);

    reverseToCoolant(Qf);
    reverseToCoolant(nf);

    const fvMesh& mesh = coolantMesh();

    scalarField H;
    scalarField HT;
    coolantConductance(H, HT);

    const scalarField Ac(coolantArea());

    const bool power = (structureModel_ == "fixedPower");

    volScalarField& coolantField =
        mesh.lookupObjectRef<volScalarField>
        (
            power ? "powerDensity.fixedPower" : "T.fixedTemperature"
        );

    const scalarField* alphaPtr =
        power
      ? &mesh.lookupObject<volScalarField>("alpha.powerModel").primitiveField()
      : nullptr;

    const scalarField& V = mesh.V().field();

    label nNoArea = 0;
    label nOwned = 0;

    // Owners of the coolant cells (checked at the first update only)
    label me = -1;
    labelList dummy;
    labelList& owner = checked_ ? dummy : cellOwners()(mesh.name());
    if (!checked_)
    {
        if (owner.size() != mesh.nCells())
        {
            owner.setSize(mesh.nCells(), -1);
        }
        const word meName
        (
            patch().boundaryMesh().mesh().name() + ':' + patch().name()
        );
        me = ownerNames().find(meName);
        if (me < 0)
        {
            me = ownerNames().size();
            ownerNames().push_back(meName);
        }
    }

    forAll(Qf, celli)
    {
        if (nf[celli] < 0.5)
        {
            continue;
        }

        if (power)
        {
            // fixedPower: the power of the structure is the heat of the
            // faces, alpha*powerDensity*V = Q_c; the coolant computes the
            // structure temperature with its own closures
            const scalar aV = (*alphaPtr)[celli]*V[celli];

            if (Ac[celli] <= VSMALL || aV <= VSMALL)
            {
                ++nNoArea;
            }
            else
            {
                coolantField[celli] = Qf[celli]/aV;
            }
        }
        else
        {
            // fixedTemperature: the structure temperature that makes the
            // coolant receive Q_c, A_c (H T_s - HT) = Q_c
            const scalar HA = H[celli]*Ac[celli];

            if (Ac[celli] <= VSMALL)
            {
                ++nNoArea;
            }

            if (HA > VSMALL)
            {
                coolantField[celli] = (HT[celli]*Ac[celli] + Qf[celli])/HA;
            }
        }

        // Check that a cell receives heat from one patch only
        if (!checked_)
        {
            if (owner[celli] < 0)
            {
                owner[celli] = me;
                ++nOwned;
            }
            else if (owner[celli] != me)
            {
                FatalErrorInFunction
                    << "Cell " << celli << " of region " << mesh.name()
                    << " receives heat from the patches "
                    << ownerNames()[owner[celli]] << " and "
                    << ownerNames()[me] << " (" << typeName << ")." << nl
                    << "    All the faces that exchange heat with a cell of"
                    << " the coolant must be in one patch."
                    << exit(FatalError);
            }
        }
    }

    coolantField.correctBoundaryConditions();

    if (!checked_)
    {
        reduce(nNoArea, sumOp<label>());
        if (nNoArea)
        {
            FatalErrorInFunction
                << "Patch " << patch().name() << " of field "
                << internalField().name() << " in region "
                << patch().boundaryMesh().mesh().name() << " is mapped to "
                << nNoArea << " cells of region " << mesh.name()
                << " without an active " << structureModel_
                << " structure (volumetricArea.activeStructure = 0"
                << (power ? " or alpha.powerModel = 0)." : ").") << nl
                << "    The coolant cells next to the wall need a structure"
                << " with a " << structureModel_ << " power model"
                << (power ? " and a volumeFraction > 0." : ".")
                << exit(FatalError);
        }

        reduce(nOwned, sumOp<label>());
        Info<< typeName << ": patch " << patch().name() << " of region "
            << patch().boundaryMesh().mesh().name() << " exchanges heat with "
            << nOwned << " cells of region " << mesh.name() << endl;

        checked_ = true;
    }

    if (debug)
    {
        const scalar Qwall = gSum(h_*(Tf - Tref_)*patch().magSf());
        Info<< typeName << ": " << patch().boundaryMesh().mesh().name() << ':'
            << patch().name() << " -> " << mesh.name()
            << " heat [W]: " << Qwall << endl;
    }

    UPstream::msgType(oldTag);
}


Foam::HashTable<Foam::labelList>&
Foam::porousStructureCoupledTemperatureFvPatchScalarField::cellOwners()
{
    static HashTable<labelList> owners;
    return owners;
}


Foam::DynamicList<Foam::word>&
Foam::porousStructureCoupledTemperatureFvPatchScalarField::ownerNames()
{
    static DynamicList<word> names;
    return names;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::porousStructureCoupledTemperatureFvPatchScalarField::
porousStructureCoupledTemperatureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    temperatureCoupledBase(patch()),
    mappedPatchBase(p.patch()),
    structureModel_("fixedPower"),
    thicknessLayers_(),
    kappaLayers_(),
    h_(),
    Tref_(),
    checked_(false)
{
    this->refValue() = Zero;
    this->refGrad() = Zero;
    this->valueFraction() = 0.0;
}


Foam::porousStructureCoupledTemperatureFvPatchScalarField::
porousStructureCoupledTemperatureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF),
    temperatureCoupledBase(patch(), dict),
    mappedPatchBase(p.patch(), samplingDict(dict)),
    structureModel_
    (
        dict.getOrDefault<word>("structureModel", "fixedPower")
    ),
    thicknessLayers_(),
    kappaLayers_(),
    h_(),
    Tref_(),
    checked_(false)
{
    if
    (
        mode() != mappedPatchBase::NEARESTONLYCELL
     && mode() != mappedPatchBase::NEARESTCELL
    )
    {
        FatalIOErrorInFunction(dict)
            << "sampleMode of patch " << p.name() << " must be "
            << mappedPatchBase::sampleModeNames_
               [
                   mappedPatchBase::NEARESTONLYCELL
               ]
            << " (default) or "
            << mappedPatchBase::sampleModeNames_
               [
                   mappedPatchBase::NEARESTCELL
               ]
            << ": the condition samples the cells of the coolant."
            << exit(FatalIOError);
    }

    if
    (
        structureModel_ != "fixedPower"
     && structureModel_ != "fixedTemperature"
    )
    {
        FatalIOErrorInFunction(dict)
            << "structureModel of patch " << p.name() << " must be fixedPower"
            << " (default) or fixedTemperature, not " << structureModel_
            << exit(FatalIOError);
    }

    if (sampleRegion() == p.boundaryMesh().mesh().name())
    {
        FatalIOErrorInFunction(dict)
            << "sampleRegion of patch " << p.name() << " must be the coolant"
            << " region, not the region of the patch."
            << exit(FatalIOError);
    }

    if (dict.readIfPresent("thicknessLayers", thicknessLayers_))
    {
        dict.readEntry("kappaLayers", kappaLayers_);

        if (kappaLayers_.size() != thicknessLayers_.size())
        {
            FatalIOErrorInFunction(dict)
                << "thicknessLayers and kappaLayers must have the same size"
                << exit(FatalIOError);
        }
        forAll(kappaLayers_, i)
        {
            if (kappaLayers_[i] <= 0 || thicknessLayers_[i] < 0)
            {
                FatalIOErrorInFunction(dict)
                    << "kappaLayers must be positive and thicknessLayers"
                    << " not negative"
                    << exit(FatalIOError);
            }
        }
    }

    this->readValueEntry(dict, IOobjectOption::MUST_READ);

    if (this->readMixedEntries(dict))
    {
        // Restart: the coefficients of the last update, until the next one
    }
    else
    {
        // Adiabatic until the coolant is available
        this->refValue() = *this;
        this->refGrad() = Zero;
        this->valueFraction() = 0.0;
    }
}


Foam::porousStructureCoupledTemperatureFvPatchScalarField::
porousStructureCoupledTemperatureFvPatchScalarField
(
    const porousStructureCoupledTemperatureFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper),
    temperatureCoupledBase(patch(), ptf),
    mappedPatchBase(p.patch(), ptf),
    structureModel_(ptf.structureModel_),
    thicknessLayers_(ptf.thicknessLayers_),
    kappaLayers_(ptf.kappaLayers_),
    h_(),
    Tref_(),
    checked_(false)
{}


Foam::porousStructureCoupledTemperatureFvPatchScalarField::
porousStructureCoupledTemperatureFvPatchScalarField
(
    const porousStructureCoupledTemperatureFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(ptf, iF),
    temperatureCoupledBase(patch(), ptf),
    mappedPatchBase(ptf.patch().patch(), ptf),
    structureModel_(ptf.structureModel_),
    thicknessLayers_(ptf.thicknessLayers_),
    kappaLayers_(ptf.kappaLayers_),
    h_(ptf.h_),
    Tref_(ptf.Tref_),
    checked_(ptf.checked_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::porousStructureCoupledTemperatureFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    mixedFvPatchScalarField::autoMap(m);
    temperatureCoupledBase::autoMap(m);
    mappedPatchBase::clearOut();
    h_.clear();
    Tref_.clear();
}


void Foam::porousStructureCoupledTemperatureFvPatchScalarField::rmap
(
    const fvPatchScalarField& ptf,
    const labelList& addr
)
{
    mixedFvPatchScalarField::rmap(ptf, addr);

    const auto& tiptf =
        refCast<const porousStructureCoupledTemperatureFvPatchScalarField>
        (
            ptf
        );

    temperatureCoupledBase::rmap(tiptf, addr);
    h_.clear();
    Tref_.clear();
}


void Foam::porousStructureCoupledTemperatureFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    if (!coolantReady())
    {
        mixedFvPatchScalarField::updateCoeffs();
        return;
    }

    // Since we're inside initEvaluate/evaluate there might be processor
    // comms underway. Change the tag we use.
    const int oldTag = UPstream::incrMsgType();

    mapCoolant();

    const scalarField& Tp = *this;
    const scalarField KDelta(kappa(Tp)*patch().deltaCoeffs());

    // q = h (T_f - T_ref) on the face and q = kappa delta (T_P - T_f) on the
    // wall side: a mixed condition with reference value T_ref and weight
    // h/(h + kappa delta)
    this->refValue() = Tref_;
    this->refGrad() = Zero;
    this->valueFraction() = h_/(h_ + KDelta);

    mixedFvPatchScalarField::updateCoeffs();

    UPstream::msgType(oldTag);
}


void Foam::porousStructureCoupledTemperatureFvPatchScalarField::evaluate
(
    const Pstream::commsTypes commsType
)
{
    mixedFvPatchScalarField::evaluate(commsType);
    updateCoolant();
}


void Foam::porousStructureCoupledTemperatureFvPatchScalarField::write
(
    Ostream& os
) const
{
    mixedFvPatchScalarField::write(os);
    temperatureCoupledBase::write(os);

    // The sampling entries of this condition. Not mappedPatchBase::write,
    // whose 'offsetMode uniform;' cannot be read back by utilities that do
    // not load this library (the generic patch field takes 'uniform' for
    // the start of a field)
    os.writeEntry("sampleMode", mappedPatchBase::sampleModeNames_[mode()]);
    os.writeEntry("sampleRegion", sampleRegion());
    switch (offsetMode_)
    {
        case mappedPatchBase::UNIFORM:
        {
            os.writeEntry("offset", offset_);
            break;
        }
        case mappedPatchBase::NONUNIFORM:
        {
            offsets_.writeEntry("offsets", os);
            break;
        }
        case mappedPatchBase::NORMAL:
        {
            os.writeEntry
            (
                "offsetMode",
                mappedPatchBase::offsetModeNames_[mappedPatchBase::NORMAL]
            );
            os.writeEntry("distance", distance_);
            break;
        }
    }
    os.writeEntryIfDifferent<word>
    (
        "structureModel",
        word("fixedPower"),
        structureModel_
    );
    if (thicknessLayers_.size())
    {
        thicknessLayers_.writeEntry("thicknessLayers", os);
        kappaLayers_.writeEntry("kappaLayers", os);
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        porousStructureCoupledTemperatureFvPatchScalarField
    );
}

// ************************************************************************* //
