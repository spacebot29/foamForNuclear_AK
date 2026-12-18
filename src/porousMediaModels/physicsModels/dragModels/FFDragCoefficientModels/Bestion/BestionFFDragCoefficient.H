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
    Foam::FFDragCoefficientModels::Bestion

Description
    Bestion model for interfacial friction with a profile-slip factor:
    fd = 2 a (1-a)^3 (Dh_d/Dh_c) (rho_v/rho_l) Ps/Cm^2, Cm = 0.188, with a the
    normalized vapour fraction,
    Ps = ((1 - C0 a)|U_v|/(1-a) - C0 |U_l|)^2/|U_r|^2 limited to
    [0.05, maxProfileSlip] (TRACE theory manual, eq. 4-17, with an upper limit) and
    C0 = 1.2 - 0.2 sqrt(rho_v/rho_l).

\mainauthor
    Gauthier Lazare (gauthier.lazare@epfl.ch)

SourceFiles
    BestionFFDragCoefficient.C

\*---------------------------------------------------------------------------*/

#ifndef BestionFFDragCoefficient_H
#define BestionFFDragCoefficient_H

#include "FFDragCoefficientModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Forward declarations
class FFPair;

namespace FFDragCoefficientModels
{

/*---------------------------------------------------------------------------*\
                           Class Bestion Declaration
\*---------------------------------------------------------------------------*/

class Bestion
:
    public FFDragCoefficientModel
{
protected:

    //- Reference to vapour phase
    const fluid& vapour_;

    //- Reference to liquid phase
    const fluid& liquid_;

    //- Upper limit of the profile-slip factor (maxProfileSlip, default 20):
    //  Ps grows without bound as the relative velocity vanishes
    const scalar maxPs_;

public:

    TypeName("Bestion");

    //- Constructors

        //- Construct for a fluid-fluid pair
        Bestion
        (
            const FFPair& pair,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~Bestion(){}


    //- Member Functions

        //- Drag coefficient
        virtual scalar value(const label& celli) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace FFDragCoefficientModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
