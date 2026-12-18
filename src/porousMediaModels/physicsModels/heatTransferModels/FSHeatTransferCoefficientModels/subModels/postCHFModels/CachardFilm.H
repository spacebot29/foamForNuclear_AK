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
    Vapour-film thickness of the Cachard models of inverted annular film
    boiling (CachardLiquid, CachardVapour), from the void fraction, as in the
    TRACE V5.0 theory manual (USNRC, ADAMS ML120060218):
    - rod bundle (eq. 6-155), the film spread uniformly around the rods:
        delta = Dh/2 (sqrt(1 + alpha Dh/D) - 1)
      with D the rod diameter. TRACE writes 4/pi (P/D)^2 - 1 in place of
      Dh/D, which is equal for a square lattice of pitch P; Dh/D is the ratio
      of the flow area to the area of the rods for any lattice and keeps the
      film consistent with the hydraulic diameter of each zone. The prefactor
      Dh/2 is that printed in TRACE (a film uniform around the rod would give
      D/2); it is kept, since the Nusselt correlation was fitted with it;
    - tube (eq. 6-149):
        delta = Dh/2 (1 - sqrt(1 - alpha)).
    The geometry is read from the model dictionary: geometry rodBundle
    (default; pinDiameter required) or tube.

\*---------------------------------------------------------------------------*/

#ifndef CachardFilm_H
#define CachardFilm_H

#include "dictionary.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace CachardFilm
{

//- Geometry of the Cachard models: true for a tube, false for a rod bundle;
//  rodDiameter is set for a rod bundle only
inline bool readTube(const dictionary& dict, scalar& rodDiameter)
{
    const word geometry(dict.getOrDefault<word>("geometry", "rodBundle"));
    if (geometry == "tube")
    {
        rodDiameter = 0;
        return true;
    }
    if (geometry != "rodBundle")
    {
        FatalIOErrorInFunction(dict)
            << "geometry " << geometry << " not known: use rodBundle "
            << "(with pinDiameter) or tube" << exit(FatalIOError);
    }
    rodDiameter = dict.get<scalar>("pinDiameter");
    if (rodDiameter <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "pinDiameter " << rodDiameter << " must be positive"
            << exit(FatalIOError);
    }
    return false;
}

//- Vapour-film thickness [m] for the void fraction alpha, the hydraulic
//  diameter Dh of the channel and the rod diameter (rod bundle)
inline scalar thickness
(
    const scalar alpha,
    const scalar Dh,
    const bool tube,
    const scalar rodDiameter
)
{
    const scalar a(min(max(alpha, 0.0), 1.0));
    if (tube)
    {
        return 0.5*Dh*(1.0 - sqrt(1.0 - a));
    }
    return 0.5*Dh*(sqrt(1.0 + a*Dh/rodDiameter) - 1.0);
}

} // End namespace CachardFilm
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
