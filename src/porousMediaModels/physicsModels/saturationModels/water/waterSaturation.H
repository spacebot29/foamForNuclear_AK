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
    Foam::saturationModels::water

Description
    Saturation model for water based on an interpolation of NIST data in the
    0.01-350 *C range in the form Psat = A*(T-B)^C. The fit is applied without
    limits outside that range. The NIST data can be found at:
    https://www.nist.gov/system/files/documents/srd/NISTIR5078-Tab1.pdf

Author
    Stefan Radman (sradman@pm.me / stefan.radman@epfl.ch)

SourceFiles
    waterSaturation.C

\*---------------------------------------------------------------------------*/

#ifndef waterSaturation_H
#define waterSaturation_H

#include "saturationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace saturationModels
{

/*---------------------------------------------------------------------------*\
                         Class water Declaration
\*---------------------------------------------------------------------------*/

class water
:
    public saturationModel
{
private :

    const volScalarField& iT_;

    const volScalarField& p_;

    //- Coeffs
    const scalar A_;
    const scalar B_;
    const scalar C_;

public:

    TypeName("water");

    //- Constructors

        //- Construct from a dictionary
        water
        (
            const phaseChangeModel& pcm,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~water(){}

    //- Member Functions

        virtual scalar valueTSat(const label& celli) const;

        virtual scalar valuePSat(const label& celli) const;

        virtual scalar valueLnPSat(const label& celli) const;

        virtual scalar valuePSatPrime(const label& celli) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace saturationModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
