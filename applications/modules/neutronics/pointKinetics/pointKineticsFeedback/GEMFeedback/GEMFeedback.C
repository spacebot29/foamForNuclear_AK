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

#include "GEMFeedback.H"
#include "pointKineticsFeedback.H"
#include "interpolateReactivityMap.H"
#include "surfaceFields.H"
#include "emptyPolyPatch.H"
#include "processorPolyPatch.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{
    defineTypeNameAndDebug(GEMFeedback, 0);
    addToRunTimeSelectionTable
    (
        reactivityFeedback,
        GEMFeedback,
        dictionary
    );
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::neutronicsModels::GEMFeedback::setZoneFaces()
{
    const fvMesh& THMesh(mesh_.time().lookupObjectRef<fvMesh>(fluidRegion_));
    phiPtr_ = THMesh.findObject<surfaceScalarField>("phi");

    // The region solver creates phi (onePhase, twoPhase); every processor
    // has the same objects, so all stop together
    if (phiPtr_ == nullptr)
    {
        FatalErrorInFunction
            << "The GEM term " << name() << " reads the face flux phi of"
            << " region " << fluidRegion_ << ", which has none. Name in"
            << " fluidRegion (fluidRegionName of nuclearData or"
            << " neutronicsProperties for the flat keywords) a fluid region"
            << " whose solver creates phi"
            << " (onePhase, twoPhase). Face fields of region " << fluidRegion_
            << ": " << flatOutput(THMesh.sortedNames<surfaceScalarField>())
            << exit(FatalError);
    }

    // The faces of the zone, in the zone orientation (flipMap). An internal
    // face takes phi of the face, a boundary face the value of its patch,
    // and faces on empty patches carry no flux. A face on a processor patch
    // belongs to the zone on both processors: it is counted once, on the
    // owner side. decomposePar flips the flipMap entry of every face it
    // turns, so the sum is the same as in serial
    const faceZone& zone(THMesh.faceZones()[flowFaceZone_]);
    const boolList& flip(zone.flipMap());
    const polyBoundaryMesh& patches(THMesh.boundaryMesh());

    DynamicList<label> faces(zone.size());
    DynamicList<label> facePatches(zone.size());
    DynamicList<bool> faceFlips(zone.size());
    forAll(zone, i)
    {
        const label facei(zone[i]);
        label patchi(-1);
        label patchFacei(facei);

        if (!THMesh.isInternalFace(facei))
        {
            patchi = patches.whichPatch(facei);
            const polyPatch& pp(patches[patchi]);
            if
            (
                isA<emptyPolyPatch>(pp)
             || (
                    isA<processorPolyPatch>(pp)
                 && !refCast<const processorPolyPatch>(pp).owner()
                )
            )
            {
                continue;
            }
            patchFacei = facei - pp.start();
        }

        faces.append(patchFacei);
        facePatches.append(patchi);
        faceFlips.append(flip[i]);
    }
    phiFaces_.transfer(faces);
    phiPatches_.transfer(facePatches);
    phiFlips_.transfer(faceFlips);

    // The reference flow is the one at the start of the transient: on a
    // restart it was read from reactorState
    if (!intPhiRefRestored_)
    {
        intPhiRef_ = zoneFlow();
    }

    // The level correlation takes the flow divided by the reference flow
    if (intPhiRef_ == 0)
    {
        FatalErrorInFunction
            << "The reference flow of the GEM term " << name()
            << " through faceZone " << flowFaceZone_ << " of region "
            << fluidRegion_ << " is 0 ("
            << (
                   intPhiRefRestored_
                 ? "GEMReferencePhi of reactorState"
                 : "the flow at the first solve of the transient"
               )
            << "): the GEM level is computed from the flow divided by this"
            << " reference. "
            << (
                   intPhiRefRestored_
                 ? "Set GEMReferencePhi of reactorState to the flow at the"
                   " start of the transient"
                 : "Give flowFaceZone (GEMFlowFaceZone of nuclearData for the"
                   " flat keywords) a faceZone that the flow crosses"
               )
            << exit(FatalError);
    }
}


Foam::scalar Foam::neutronicsModels::GEMFeedback::zoneFlow() const
{
    const surfaceScalarField& phi(*phiPtr_);

    // Sum of the face fluxes, which are already flows through the faces
    // (unit of phi); earlier versions multiplied each by the face area
    scalar flow(0);
    forAll(phiFaces_, i)
    {
        const label patchi(phiPatches_[i]);
        const scalar phif
        (
            patchi < 0
          ? phi[phiFaces_[i]]
          : phi.boundaryField()[patchi][phiFaces_[i]]
        );
        flow += phiFlips_[i] ? -phif : phif;
    }

    return returnReduce(flow, sumOp<scalar>());
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::neutronicsModels::GEMFeedback::calcReactivity()
{
    if (!active_)
    {
        return 0;
    }

    if (phiPtr_ == nullptr)
    {
        setZoneFaces();
    }

    const scalar intPhiFrac(zoneFlow()/intPhiRef_);

    // Specific FFTF relationship between flow fraction and GEM sodium level
    level_ =
        (265.0-539504/(2440.13+sqr(intPhiFrac*100)))/100
    -   sodiumLevelRef_;

    Info<< "Level is " << level_ << endl;

    // End values outside the map
    bool inRange(false);
    const scalar reactivity
    (
        interpolateReactivityMap(reactivityMap_, level_, true, inRange)
    );

    if (inRange)
    {
        Info<< "Reactivity finally is " << reactivity << endl;
    }

    return reactivity;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::GEMFeedback::GEMFeedback
(
    const word& name,
    const dictionary& dict,
    pointKineticsFeedback& feedback
)
:
    reactivityFeedback(name),
    mesh_(feedback.mesh()),
    reactivityMap_
    (
        dict.getOrDefault<List<Pair<scalar>>>
        (
            "reactivityMap",
            List<Pair<scalar>>()
        )
    ),
    active_(reactivityMap_.size() > 1),
    sodiumLevelRef_(active_ ? dict.get<scalar>("sodiumLevelRef") : 0),
    flowFaceZone_(active_ ? dict.get<word>("flowFaceZone") : word::null),
    fluidRegion_(dict.getOrDefault<word>("fluidRegion", "fluidRegion")),
    phiPtr_(nullptr),
    intPhiRef_
    (
        feedback.restart()
      ? feedback.reactorState().getOrDefault<scalar>
        (
            "GEMReferencePhi",
            0,
            keyType::LITERAL
        )
      : 0
    ),
    intPhiRefRestored_
    (
        feedback.restart()
     && feedback.reactorState().found("GEMReferencePhi", keyType::LITERAL)
    ),
    phiFaces_(0),
    phiPatches_(0),
    phiFlips_(0),
    level_(0)
{
    // The map must be indexed by descending sodium level values (the flat
    // keyword GEMReactivityMap is checked before, with its own message)
    if (active_ && !descendingLevels(reactivityMap_))
    {
        FatalIOErrorInFunction(dict)
            << "reactivityMap of the reactivity term " << name
            << " should be indexed by descending sodium level values"
            << exit(FatalIOError);
    }

    // GEMReferenceFlow, written by earlier versions, is the flow weighted
    // by the face areas: this version does not read it, and a restart that
    // would take the reference from the current flow instead stops
    const dictionary& reactorState(feedback.reactorState());
    if
    (
        active_
     && feedback.restart()
     && !intPhiRefRestored_
     && reactorState.found("GEMReferenceFlow", keyType::LITERAL)
    )
    {
        FatalIOErrorInFunction(reactorState)
            << "GEMReferenceFlow of reactorState was written by a version"
            << " before GEMReferencePhi, in another unit: the sum of the face"
            << " flux phi times the face area over the GEM face zone (m5/s"
            << " with a volumetric phi). The GEM term " << name << " takes its"
            << " reference from GEMReferencePhi, the sum of phi over"
            << " flowFaceZone at the start of the transient (unit of phi),"
            << " and this version does not read GEMReferenceFlow. The old"
            << " value cannot be converted, since that needs the face fluxes"
            << " at the start of the transient: restart the transient from"
            << " its steady state"
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::neutronicsModels::GEMFeedback::descendingLevels
(
    const List<Pair<scalar>>& map
)
{
    for (label i = 0; i < map.size()-1; i++)
    {
        if (map[i].first() <= map[i+1].first())
        {
            return false;
        }
    }

    return true;
}


void Foam::neutronicsModels::GEMFeedback::writeRestartState
(
    dictionary& reactorState
) const
{
    // GEM reference flow, established at the first solve of the transient
    if (phiPtr_ != nullptr)
    {
        reactorState.set("GEMReferencePhi", intPhiRef_);
    }
}


void Foam::neutronicsModels::GEMFeedback::writeState(Ostream& os) const
{
    if (active_)
    {
        os  << ", level " << level_ << " m";
    }
}


// ************************************************************************* //
