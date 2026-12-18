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

Class
    Foam::twoPhaseDragMultiplierModels::LottesFlinnNguyen

Description
    Model in the spirit of Lottes-Flinn, i.e.:

    phi2 = 1/(alpha^exp)

    with alpha being the normalized phase fraction (by the void fraction) of
    the multiplierFluid and exp defaulting to 2 (which is the actual
    Lottes-Flinn model). The exp can be user-provided (it is known from e.g.
    TRACE development that this exponent can be slightly smaller for bubbly
    flows, e.g. in the 1.7-1.8 range). The actual phase-fraction of the vapour
    is computed via the correlation by Nguyen:
    H. Nguyen "A finite element method for one-dimensional sodium boiling
    simulation" in Third International Topical Meeting on Reactor
    Thermal-hydraulics, p.17C

\mainauthor
    Stefan Radman (sradman@protonmail.com / stefan.radman@epfl.ch)

SourceFiles
    LottesFlinnNguyen.C
    newLottesFlinnNguyen.C

\*---------------------------------------------------------------------------*/

#ifndef LottesFlinnNguyenTwoPhaseDragMultiplier_H
#define LottesFlinnNguyenTwoPhaseDragMultiplier_H

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "twoPhaseDragMultiplierModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace twoPhaseDragMultiplierModels
{

/*---------------------------------------------------------------------------*\
                    Class LottesFlinnNguyen Declaration
\*---------------------------------------------------------------------------*/

class LottesFlinnNguyen
:
    public twoPhaseDragMultiplierModel
{
private:

    //- exp in phi2 = 1/(alpha^exp)
    scalar exp_;

public:

    //- Runtime type information
    TypeName("LottesFlinnNguyen");

    // Constructors

        LottesFlinnNguyen
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~LottesFlinnNguyen(){}

    // Member Functions

        //- Return multiplier
        virtual scalar phi2(const label& celli) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace twoPhaseDragMultiplierModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
