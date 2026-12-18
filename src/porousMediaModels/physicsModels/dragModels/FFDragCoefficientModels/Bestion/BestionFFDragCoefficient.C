/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
-------------------------------------------------------------------------------
License
    This file is part of GeN-Foam.

    GeN-Foam is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    GeN-Foam is distributed in the hope that it will be useful, but WITHOUT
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

#include "FFPair.H"
#include "BestionFFDragCoefficient.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace FFDragCoefficientModels
{
    defineTypeNameAndDebug(Bestion, 0);
    addToRunTimeSelectionTable
    (
        FFDragCoefficientModel,
        Bestion,
        FFDragCoefficientModels
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::FFDragCoefficientModels::Bestion::Bestion
(
    const FFPair& pair,
    const dictionary& dict,
    const objectRegistry& objReg
)
:
    FFDragCoefficientModel
    (
        pair,
        dict,
        objReg
    ),
    vapour_
    (
        (pair.fluid1().isGas()) ? pair.fluid1() : pair.fluid2()
    ),
    liquid_
    (
        (!pair.fluid1().isGas()) ? pair.fluid1() : pair.fluid2()
    ),
    maxPs_(dict.getOrDefault<scalar>("maxProfileSlip", 20))
{
    if (maxPs_ < 0.05)
    {
        FatalIOErrorInFunction(dict)
            << "maxProfileSlip " << maxPs_ << " is below the lower limit "
            << "0.05 of the profile-slip factor" << exit(FatalIOError);
    }
    const fluid& fluid1(pair.fluid1());
    const fluid& fluid2(pair.fluid2());
    if
    (
        !(fluid1.isLiquid() and fluid2.isGas()) and
        !(fluid2.isLiquid() and fluid1.isGas())
    )
    {
        FatalErrorInFunction
            << "The Bestion model only works for liquid-gas systems. Set "
            << "the stateOfMatter entry in "
            << "phaseProperties." << fluid1.name() << "Properties and/or "
            << "phaseProperties." << fluid2.name() << "Properties to "
            << "distinguish between gas and liquid"
            << exit(FatalError);
    }
}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::FFDragCoefficientModels::Bestion::value
(
    const label& celli
) const
{
    scalar avap(vapour_.normalized()[celli]);
	const scalar Cm (0.188);
    scalar Co(1.2-0.2*sqrt(vapour_.rho()[celli]/liquid_.rho()[celli])); // Global Formula used in previous TRACE
    //- Profile-slip factor (TRACE theory manual, eq. 4-17): the square of
    //  the area-averaged relative velocity over the square of the relative
    //  velocity, limited from below by 0.05 as in TRACE and from above by
    //  maxProfileSlip, compared without dividing by a vanishing relative
    //  velocity
    scalar Ps(1.0);
    if (Co != 1.0)
    {
        const scalar slip2
        (
            sqr
            (
                (1.0-Co*avap)*vapour_.magU()[celli]/max(1.0-avap,SMALL)
              - Co*liquid_.magU()[celli]
            )
        );
        const scalar Ur2(sqr(pair_.magUr()[celli]));
        Ps = (slip2 >= maxPs_*Ur2) ? maxPs_ : max(slip2/Ur2, 0.05);
    }
    return 2.0*avap*pow(1.0-avap,3)*(pair_.DhDispersed()[celli]/pair_.DhContinuous()[celli])*(vapour_.rho()[celli]/liquid_.rho()[celli])*Ps/pow(Cm,2);
}


// ************************************************************************* //
