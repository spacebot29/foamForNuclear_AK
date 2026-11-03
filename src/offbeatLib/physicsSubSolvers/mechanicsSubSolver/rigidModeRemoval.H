/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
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

Class
    Foam::rigidModeRemoval

Description
    Per-body treatment of the free rigid-body modes (twist about the pin axis,
    lateral and axial translation) of a displacement field: a spring that acts
    only on these modes (spring) or removal after each solve (perBody).
    Bodies are the disconnected cell sets of the mesh (regionSplit, faces of
    regionCoupledOFFBEAT patches do not connect bodies). The modes that the
    symmetry planes of a body block are not treated for that body; each mode
    can have its own spring factor. Strains and stresses are unchanged by the
    treated modes. The net boundary force and torque of each body are
    reported once per outer iteration as the reaction the treated modes would
    have to carry. Owned by the mechanics sub-solver.

\par Documentation
    See rigidModeRemoval.yaml for full options reference.

SourceFiles
    rigidModeRemoval.C

\mainauthor
    A. Scolaro - PSI

\*---------------------------------------------------------------------------*/

#ifndef rigidModeRemoval_H
#define rigidModeRemoval_H

#include "fvMesh.H"
#include "volFields.H"
#include "fvMatrices.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class rigidModeRemoval Declaration
\*---------------------------------------------------------------------------*/

class rigidModeRemoval
{
    // Private data

        //- Mesh
        const fvMesh& mesh_;

        //- perBody (removal after the solve) or spring (before the solve)
        word type_;

        //- Spring coefficient relative to the matrix diagonal of each cell
        scalar springFactor_;

        //- Spring factor of the twist (default springFactor)
        scalar twistFactor_;

        //- Spring factor of the lateral translation (default springFactor)
        scalar lateralFactor_;

        //- Spring factor of the axial translation (default springFactor)
        scalar axialFactor_;

        //- Body index of each cell
        labelList body_;

        //- Number of bodies
        label nBodies_;

        //- Remove the twist about the axis
        bool twist_;

        //- Remove the translation normal to the axis
        bool lateral_;

        //- Remove the translation along the axis
        bool axial_;

        //- Anchor of the lateral spring: zero or oldTime (rigid lateral
        //- position at the start of the time step)
        word lateralAnchor_;

        //- Print body reactions at each call
        bool report_;

        //- Axis (unit vector)
        vector axis_;

        //- Bodies that are processed (all if no patches are given)
        boolList active_;

        //- Body volume
        scalarField V_;

        //- Body centroid
        vectorField centre_;

        //- Body polar moment about the axis, sum(V r_perp^2)
        scalarField Jaxis_;

        //- Number of cells of each body
        labelList nCells_;

        //- Twist of the body blocked by a symmetry plane containing the axis
        boolList twistBlocked_;

        //- Axial translation of the body blocked by a symmetry plane normal
        //- to the axis
        boolList axialBlocked_;

        //- Number of lateral directions of the body blocked by symmetry
        //- planes (0, 1 or 2)
        labelList nLateralBlocked_;

        //- Free lateral direction of a body with one blocked direction
        vectorField lateralDir_;

        //- Spring factor of each group of modes with the same factor
        scalarList groupFactor_;

        //- Group contains the twist
        boolList groupTwist_;

        //- Group contains the lateral translation
        boolList groupLateral_;

        //- Group contains the axial translation
        boolList groupAxial_;

        //- Rigid lateral translation of each body treated in the last apply (m)
        vectorField transLat_;

        //- Rigid axial translation of each body treated in the last apply (m)
        vectorField transAx_;

        //- Rigid twist of each body treated in the last apply (rad)
        scalarField omega_;

        //- Matrix diagonal of each cell before the spring in the last
        //- constrain (N/m)
        scalarField springDiag_;

        //- Lateral spring anchor of each body in the last constrain (m)
        vectorField anchor_;

        //- Spring force above the warning limit already reported
        bool warned_;

    // Private Member Functions

        //- Modes blocked by the symmetry planes of each body
        void symmetryModes();

        //- Selected free rigid modes of each body: lateral and axial
        //- translation and twist (rad)
        void rigidPart
        (
            const vectorField& d,
            vectorField& transLat,
            vectorField& transAx,
            scalarField& omega
        ) const;

        //- Disallow default bitwise copy construct
        rigidModeRemoval(const rigidModeRemoval&);

        //- Disallow default bitwise assignment
        void operator=(const rigidModeRemoval&);

public:

    // Constructors

        //- Construct from mesh and the rigidModes sub-dictionary
        rigidModeRemoval(const fvMesh& mesh, const dictionary& dict);

    //- Destructor
    ~rigidModeRemoval();

    // Member Functions

        //- Optional rigid-mode treatment from the rigidModes sub-dictionary of
        //- stressAnalysis: empty if it is missing or of type none
        static autoPtr<rigidModeRemoval> New
        (
            const fvMesh& mesh,
            const dictionary& stressControl
        );

        //- Before the solve: add the spring if the type is spring
        void constrain(fvVectorMatrix& DEqn);

        //- After the solve: remove the modes from D (perBody) or only record
        //- them (spring), updating the boundary conditions if D changed
        void apply(volVectorField& D);

        //- Print, once per outer iteration, the treated rigid part of D, the
        //- net boundary force and torque of each body from sigma and, for
        //- the spring, the spring force and torque on each body
        void report(const volVectorField& D, const volSymmTensorField& sigma);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
