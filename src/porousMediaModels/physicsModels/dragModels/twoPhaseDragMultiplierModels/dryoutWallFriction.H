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

Description
    Wall friction of the two-phase friction multipliers at dryout
    (twoPhaseDragMultiplierModel, entry dryoutModel). With K the two-phase
    friction force of the multiplier fluid m (KdTotU), K_o* the drag tensor
    of the other fluid o from its own drag model, rescaled to the hydraulic
    diameter of the structure, alpha_o and |U_o| the normalized volume
    fraction and the speed of o, the friction given to o alone (KdOtherU) is:
    - vapourFloor: the total friction is not less than that of o flowing
      alone at its own mass flux, F_o = K_o* alpha_o^2 |U_o| (the limit of
      the Lockhart-Martinelli form as m vanishes):
        KdOtherU = max(1 - |K|/|F_o|, 0) F_o,   KdTotU = K,
      with the norms of the tensors;
    - filmBreakdown: the film of m breaks into rivulets of thickness
      delta_c (TRACE theory manual, eq. 4-181 to 4-183), which wet the
      fraction of the wall
        f_w = min(alpha_m Dh/(4 delta_c), 1),
      with Dh the hydraulic diameter of the structure (thin-film
      approximation); the wetted part gives the two-phase friction and the
      dry part the friction of o with its own friction factor and speed:
        KdTotU = f_w K,   KdOtherU = (1 - f_w) K_o* |U_o|.

\*---------------------------------------------------------------------------*/

#ifndef dryoutWallFriction_H
#define dryoutWallFriction_H

#include "tensor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace dryoutWallFriction
{

//- Fraction of the wall wetted by the rivulets of the multiplier fluid
//  (filmBreakdown) for its normalized volume fraction alphaM, the hydraulic
//  diameter Dh of the structure and the critical film thickness deltaC
inline scalar wettedFraction
(
    const scalar alphaM,
    const scalar Dh,
    const scalar deltaC
)
{
    return min(alphaM*Dh/(4.0*deltaC), 1.0);
}

//- filmBreakdown: two-phase friction twoPhase on the wetted fraction w, and
//  the friction of the other fluid (drag tensor oKdWall, speed oMagU) on the
//  dry part
inline void filmBreakdown
(
    const scalar w,
    const tensor& twoPhase,
    const tensor& oKdWall,
    const scalar oMagU,
    tensor& KdTotU,
    tensor& KdOtherU
)
{
    KdTotU = w*twoPhase;
    KdOtherU = (1.0 - w)*oKdWall*oMagU;
}

//- vapourFloor: the two-phase friction twoPhase, and the part of the
//  friction of the other fluid alone (drag tensor oKdWall, normalized volume
//  fraction oAlpha, speed oMagU) above it
inline void vapourFloor
(
    const tensor& twoPhase,
    const tensor& oKdWall,
    const scalar oAlpha,
    const scalar oMagU,
    tensor& KdTotU,
    tensor& KdOtherU
)
{
    const tensor alone(oKdWall*sqr(oAlpha)*oMagU);
    const scalar magTwoPhase(mag(twoPhase));
    const scalar magAlone(mag(alone));
    KdTotU = twoPhase;
    KdOtherU =
        (magAlone > magTwoPhase)
      ? (1.0 - magTwoPhase/magAlone)*alone
      : tensor::zero;
}

} // End namespace dryoutWallFriction
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif
