/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2019-2020 OpenCFD Ltd.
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

#include "timeProfileMotion.H"
#include "addToRunTimeSelectionTable.H"
#include "Tuple2.H"
#include "IFstream.H"
#include "interpolateSplineXY.H"
#include "interpolateXY.H"
#include "unitConversion.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solidBodyMotionFunctions
{
    defineTypeNameAndDebug(timeProfileMotion, 0);
    addToRunTimeSelectionTable
    (
        solidBodyMotionFunction,
        timeProfileMotion,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solidBodyMotionFunctions::timeProfileMotion::timeProfileMotion
(
    const dictionary& SBMFCoeffs,
    const Time& runTime
)
:
    solidBodyMotionFunction(SBMFCoeffs, runTime),
    positionTimeProfile_
    (
        SBMFCoeffs_,
        "positionTimeProfile",
        time_
    )
{
    read(SBMFCoeffs);
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::septernion
Foam::solidBodyMotionFunctions::timeProfileMotion::transformation() const
{
    translationRotationVectors TRV(Zero, Zero);
    scalar t = time_.value();

    if (positionTimeProfile_.valid())
    {
        // Change position
        if (motionType_ == "x")
        {
            TRV[0][0] = positionTimeProfile_.value(t);
        }
        else if (motionType_ == "y")
        {
            TRV[0][1] = positionTimeProfile_.value(t);
        }
        else if (motionType_ == "z")
        {
            TRV[0][2] = positionTimeProfile_.value(t);
        }
        // Change position
        else if (motionType_ == "rx")
        {
            TRV[1][0] = positionTimeProfile_.value(t);
        }
        else if (motionType_ == "ry")
        {
            TRV[1][1] = positionTimeProfile_.value(t);
        }
        else if (motionType_ == "rz")
        {
            TRV[1][2] = positionTimeProfile_.value(t);
        }
        else
        {
            FatalErrorInFunction
                << "Invalid motion type " << motionType_
                << ". Available types: x, y, z, rx, ry, rz"
                << exit(FatalError);
        }
    }

    // Convert the rotational motion from deg to rad
    TRV[1] *= degToRad();

    quaternion R(quaternion::XYZ, TRV[1]);
    septernion TR(septernion(-CofG_ + -TRV[0])*R*septernion(CofG_));

    DebugInFunction << "Time = " << t << " transformation: " << TR << endl;

    return TR;
}


bool Foam::solidBodyMotionFunctions::timeProfileMotion::read
(
    const dictionary& SBMFCoeffs
)
{
    solidBodyMotionFunction::read(SBMFCoeffs);

    SBMFCoeffs_.readEntry("CofG", CofG_);
    SBMFCoeffs_.readEntry("motionType", motionType_);

    return true;
}


// ************************************************************************* //
