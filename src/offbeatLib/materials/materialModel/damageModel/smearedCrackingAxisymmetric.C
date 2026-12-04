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

\*---------------------------------------------------------------------------*/

#include "smearedCrackingAxisymmetric.H"
#include "addToRunTimeSelectionTable.H"
#include "globalOptions.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(smearedCrackingAxisymmetric, 0);
    addToRunTimeSelectionTable
    (
        damageModel,
        smearedCrackingAxisymmetric,
        dictionary
    );
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::smearedCrackingAxisymmetric::radius
(
    const label cellI
) const
{
    const vector& C = mesh_.C()[cellI];

    return mag(C - (C & axis_)*axis_);
}


bool Foam::smearedCrackingAxisymmetric::hoopNormal
(
    const label cellI,
    const vector& n
) const
{
    const vector& C = mesh_.C()[cellI];
    const vector r = C - (C & axis_)*axis_;
    const scalar magR = mag(r);

    return magR > SMALL and mag(n & (axis_ ^ r/magR)) > sqrt(0.5);
}


Foam::scalar Foam::smearedCrackingAxisymmetric::bandWidth
(
    const label cellI,
    const vector& n
) const
{
    // N radial cracks share the circumference
    if (hoopNormal(cellI, n))
    {
        return 2*constant::mathematical::pi*radius(cellI)/nRadialCracks_;
    }

    return smearedCracking::bandWidth(cellI, n);
}


Foam::scalar Foam::smearedCrackingAxisymmetric::maxBandWidth
(
    const label cellI
) const
{
    scalar h = smearedCracking::maxBandWidth(cellI);

    if (radialCracks_)
    {
        h = max
        (
            h,
            2*constant::mathematical::pi*radius(cellI)/nRadialCracks_
        );
    }

    return h;
}


bool Foam::smearedCrackingAxisymmetric::crackAllowed
(
    const label cellI,
    const vector& n
) const
{
    // A radial crack in a cell touching the axis removes its hoop stiffness,
    // the only thing that keeps it on the axis (no patch there)
    if (hoopNormal(cellI, n))
    {
        return radialCracks_ and (axisCellRadialCracks_ or !axisCell_[cellI]);
    }

    // Normal in the r-z plane: transverse if closer to the axis than to r.
    // With the axis not solved (1D, 1.5D) the crack strain relieves the
    // axial stress of the cell, the axial strain comes from the slice
    if (mag(n & axis_) > sqrt(0.5))
    {
        return transverseCracks_;
    }

    if (!smearedCracking::crackAllowed(cellI, n))
    {
        return false;
    }

    // At the axis the radial and hoop directions coincide: no circumferential
    // crack of zero radius
    if (!axisCellCircumferentialCracks_ and axisCell_[cellI])
    {
        return false;
    }

    return circumferentialCracks_;
}


void Foam::smearedCrackingAxisymmetric::checkMesh() const
{
    if (!axisymmetric())
    {
        FatalErrorInFunction
            << "No wedge patch found: smearedCrackingAxisymmetric is for "
            << "1D, 1.5D and r-z meshes." << nl
            << "On 2D r-theta and 3D meshes the cracks localise: use type "
            << "smearedCracking." << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::smearedCrackingAxisymmetric::smearedCrackingAxisymmetric
(
    const fvMesh& mesh,
    const dictionary& damageDict,
    const dictionary& baseDict
)
:
    smearedCracking(mesh, damageDict, baseDict),
    nRadialCracks_(0),
    axis_
    (
        mesh.lookupObject<globalOptions>("globalOptions").pinDirection()
    ),
    radialCracks_(true),
    circumferentialCracks_(true),
    transverseCracks_(false),
    axisCellCircumferentialCracks_(true),
    axisCellRadialCracks_(true),
    axisCell_(mesh.nCells(), false)
{
    axis_ /= mag(axis_);

    // Crack types and number of radial cracks
    const dictionary planesDict(damageDict.subOrEmptyDict("crackPlanes"));

    radialCracks_ = planesDict.lookupOrDefault<bool>("radial", true);
    circumferentialCracks_ =
        planesDict.lookupOrDefault<bool>("circumferential", true);

    axisCellCircumferentialCracks_ =
        planesDict.lookupOrDefault<bool>("axisCellCircumferential", true);

    axisCellRadialCracks_ =
        planesDict.lookupOrDefault<bool>("axisCellRadial", true);

    // Cells with a point on the axis
    const pointField& points = mesh.points();
    const labelListList& cellPoints = mesh.cellPoints();

    forAll(axisCell_, cellI)
    {
        const scalar rC = radius(cellI);

        forAll(cellPoints[cellI], i)
        {
            const point& p = points[cellPoints[cellI][i]];

            if (mag(p - (p & axis_)*axis_) < 1e-3*rC)
            {
                axisCell_[cellI] = true;
            }
        }
    }

    if (radialCracks_)
    {
        if (!planesDict.found("nRadial"))
        {
            FatalIOErrorInFunction(damageDict)
                << "Number of radial cracks missing: give "
                << "crackPlanes { nRadial <N>; } or crackPlanes { radial off; }"
                << exit(FatalIOError);
        }

        nRadialCracks_ = planesDict.get<label>("nRadial");

        if (nRadialCracks_ < 1)
        {
            FatalErrorInFunction
                << "crackPlanes nRadial must be at least 1." << nl
                << exit(FatalError);
        }
    }

    // Radial cracks are spaced far beyond the snap-back limit: by default
    // they open abruptly at the cracking stress
    if (!damageDict.found("snapBack"))
    {
        snapBack_ = abruptSnapBack;
    }

    // Transverse cracks by default only if the axial direction is solved
    direction iAxis = 0;

    for (direction d = 1; d < vector::nComponents; d++)
    {
        if (mag(axis_[d]) > mag(axis_[iAxis]))
        {
            iAxis = d;
        }
    }

    const bool axialSolved = mesh.solutionD()[iAxis] > 0;

    transverseCracks_ =
        planesDict.lookupOrDefault<bool>("transverse", axialSolved);

    // Axis not solved: one axial crack strain per cell (no band along the
    // axis), opening abruptly unless snapBack is given
    if (transverseCracks_ and !axialSolved)
    {
        Info<< "smearedCrackingAxisymmetric: transverse cracks with the pin "
            << "axis not solved; band width = cell height along the axis"
            << endl;
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::smearedCrackingAxisymmetric::~smearedCrackingAxisymmetric()
{}


// ************************************************************************* //
