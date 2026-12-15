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


Function
    Foam::neutronicsModels::interpolateReactivityMap

Description
    Piecewise-linear look-up of the reactivity at x in a map of
    (x, reactivity) pairs ordered by descending or ascending x, used by
    the reactivityMap of the drivelineFeedback and GEMFeedback terms of
    point kinetics (flat keywords controlRodReactivityMap and
    GEMReactivityMap). In the interval [x_0, x_1] that holds x:

    \f[
        m = \frac{y_1 - y_0}{x_1 - x_0} , \qquad y = m (x - x_0) + y_0
    \f]

    The interval of a descending map is x_1 < x <= x_0, that of an
    ascending map x_0 < x <= x_1. Where no interval holds x (outside the
    map, and at the first point of an ascending or the last point of a
    descending map) the result is 0, or with clamp the reactivity of the
    nearest end; a map with fewer than two pairs gives 0. inRange is true
    only when the result was interpolated.

\mainauthor
    Stefan Radman <stefanradman92@gmail.com; stefan.radman@epfl.ch;>;
    Carlo Fiorina <carlo.fiorina@outlook.com; carlo.fiorina@epfl.ch;>,
    EPFL (Switzerland); Thomas Guilbaud <thomas.guilbaud@epfl.ch>,
    EPFL/Transmutex SA (Switzerland): authors of the point-kinetics
    solver, from which the two look-ups were moved

\contribution
    Carlo Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA):
    one function for the two look-ups

SourceFiles
    interpolateReactivityMap.H (header only)

\*---------------------------------------------------------------------------*/

#ifndef interpolateReactivityMap_H
#define interpolateReactivityMap_H

#include "List.H"
#include "Pair.H"
#include "scalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace neutronicsModels
{

//- Reactivity at x in map [-] (see the description above)
inline scalar interpolateReactivityMap
(
    const List<Pair<scalar>>& map,
    const scalar x,
    const bool clamp,
    bool& inRange
)
{
    inRange = false;

    const label N(map.size());
    if (N < 2)
    {
        return 0;
    }

    const bool descending(map[0].first() > map[N-1].first());

    // End values where the intervals below do not hold x; inside them the
    // interpolation is unchanged
    if (clamp)
    {
        const scalar xFirst(map[0].first());
        const scalar xLast(map[N-1].first());

        if (descending ? x >= xFirst : x <= xFirst)
        {
            return map[0].second();
        }
        else if (descending ? x <= xLast : x > xLast)
        {
            return map[N-1].second();
        }
    }

    for (label i = 0; i < N-1; i++)
    {
        const scalar x0(map[i].first());
        const scalar x1(map[i+1].first());
        const scalar y0(map[i].second());
        const scalar y1(map[i+1].second());

        if
        (
            descending
          ? (x <= x0 && x > x1)
          : (x > x0 && x <= x1)
        )
        {
            inRange = true;
            const scalar m((y1-y0)/(x1-x0));
            return m*(x-x0) + y0;
        }
    }

    return 0;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace neutronicsModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
