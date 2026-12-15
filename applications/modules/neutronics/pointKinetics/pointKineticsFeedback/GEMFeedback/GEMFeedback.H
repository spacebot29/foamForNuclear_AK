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
    Foam::neutronicsModels::GEMFeedback

Description
    Reactivity term of the gas expansion modules (GEM) of the FFTF, for
    point kinetics. The flow fraction \f$f\f$ is the flow through a face
    zone of the fluid region (the sum over its faces of the face flux phi,
    with the sign of the zone orientation, in the unit of phi: kg/s with
    rhoPimpleFoam, m3/s with the other fluid solvers) divided by the flow
    at the start of the transient; the sodium level in the GEM follows the
    FFTF correlation

    \f[
        h = \frac{265 - 539504/(2440.13 + (100 f)^2)}{100} - h_{ref}
    \f]

    [m], and the reactivity is interpolated at \f$h\f$ in a map of
    (level [m], reactivity [-]) pairs ordered by descending level, with
    the end values outside the map (interpolateReactivityMap). The term
    is active only with at least two pairs in the map; the point-kinetics
    log block prints its reactivity ("-> GEM            = ") and the level
    ("GEMSodiumLevel = "). The reference flow is kept in reactorState
    (GEMReferencePhi) for restarts, so a case has at most one active GEM
    term (checked by pointKineticsFeedback). A restart that finds only
    GEMReferenceFlow, the area-weighted flow written by earlier versions,
    stops with an error.

    Dictionary entries:
    \table
        Property       | Description                  | Required  | Default
        reactivityMap  | (level [m], rho [-]) map     | no        | ()
        sodiumLevelRef | Reference level h_ref [m]    | if active |
        flowFaceZone   | Face zone of the fluid mesh  | if active |
        fluidRegion    | Fluid region (face flux phi) | no        | fluidRegion
    \endtable

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the code was moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    class for the GEM term

SourceFiles
    GEMFeedback.C

\par Documentation
    GEMFeedback.yaml

\*---------------------------------------------------------------------------*/

#ifndef GEMFeedback_H
#define GEMFeedback_H

#include "reactivityFeedback.H"
#include "surfaceFieldsFwd.H"
#include "fvMesh.H"
#include "Pair.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

/*---------------------------------------------------------------------------*\
                         Class GEMFeedback Declaration
\*---------------------------------------------------------------------------*/

class GEMFeedback
:
    public reactivityFeedback
{
    // Private Data

        //- Mesh of the neutronics region (its time registry holds the
        //  fluid region)
        const fvMesh& mesh_;

        //- Pairs of sodium level [m] (relative to sodiumLevelRef_, by
        //  descending level) and reactivity [-]
        const List<Pair<scalar>> reactivityMap_;

        //- True with at least two pairs in reactivityMap_
        const bool active_;

        //- Reference sodium level [m] (0 when not active)
        const scalar sodiumLevelRef_;

        //- Face zone of the fluid mesh through which the flow is computed
        const word flowFaceZone_;

        //- Fluid region whose phi gives the flow
        const word fluidRegion_;

        //- Face flux phi of the fluid region (kg/s with rhoPimpleFoam,
        //  m3/s with the other fluid solvers), found at the first
        //  evaluation
        const surfaceScalarField* phiPtr_;

        //- Flow through the face zone at the start of the transient, in
        //  the unit of phi (see zoneFlow())
        scalar intPhiRef_;

        //- True if intPhiRef_ was read from reactorState (restart), so that
        //  it is not re-established from the flow at the start of the run
        const bool intPhiRefRestored_;

        //- Faces of the face zone over which to compute integral flow
        //  values: the face label of an internal face, the index in its
        //  patch of a boundary face (see phiPatches_). Faces on empty
        //  patches, and faces on processor patches of which this processor
        //  is not the owner, are left out
        labelList phiFaces_;

        //- Patch of each of phiFaces_, -1 for an internal face
        labelList phiPatches_;

        //- True for each of phiFaces_ whose flux counts with the opposite
        //  sign: the flipMap entry of the face zone
        boolList phiFlips_;

        //- Sodium level at the last evaluation [m] (0 when not active)
        scalar level_;


    // Private Member Functions

        //- Find phi and the faces of the face zone; set the reference flow
        //  unless it was read from reactorState
        void setZoneFaces();

        //- Integral flow through the face zone: the sum over its faces and
        //  over all processors of phi, with the sign of the zone
        //  orientation, in the unit of phi
        scalar zoneFlow() const;


protected:

    // Protected Member Functions

        //- GEM reactivity [-] (0 when not active); sets the sodium level
        virtual scalar calcReactivity() override;


public:

    //- Runtime type information
    TypeName("GEMFeedback");


    // Constructors

        //- Construct from the name of the term, its dictionary and the
        //  container (the reference flow of a restart from its
        //  reactorState)
        GEMFeedback
        (
            const word& name,
            const dictionary& dict,
            pointKineticsFeedback& feedback
        );


    //- Destructor
    virtual ~GEMFeedback() = default;


    // Member Functions

        //- True if the levels of map are strictly descending
        static bool descendingLevels(const List<Pair<scalar>>& map);

        //- Set GEMReferencePhi in reactorState, once the reference flow
        //  is established at the first evaluation
        virtual void writeRestartState
        (
            dictionary& reactorState
        ) const override;

        //- Write the sodium level (when active)
        virtual void writeState(Ostream& os) const override;


    // Access

        //- True with at least two pairs in the reactivity map
        bool active() const noexcept
        {
            return active_;
        }

        //- Sodium level at the last evaluation [m]
        scalar level() const noexcept
        {
            return level_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
