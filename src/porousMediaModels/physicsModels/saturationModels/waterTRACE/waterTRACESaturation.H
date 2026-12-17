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
    Foam::saturationModels::waterTRACE

Description
    Saturation model for water based on TRACE, with separate correlations
    below 90.56 kPa (p limited from below to 610.8 Pa), up to 13.97 MPa, up to
    22.12 MPa and above 22.12 MPa:
    https://www.nrc.gov/docs/ML1200/ML120060218.pdf

\mainauthor
	Gauthier Lazare, Carlo Fiorina

SourceFiles
    waterTRACESaturation.C

\*---------------------------------------------------------------------------*/

#ifndef waterTRACESaturation_H
#define waterTRACESaturation_H

#include "saturationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace saturationModels
{

/*---------------------------------------------------------------------------*\
                         Class waterTRACE Declaration
\*---------------------------------------------------------------------------*/

class waterTRACE
:
    public saturationModel
{
private :

    const volScalarField& iT_;

    const volScalarField& p_;

    // Constants
    const scalar Rv_;

public:

    TypeName("waterTRACE");

    //- Constructors

        //- Construct from a dictionary
        waterTRACE
        (
            const phaseChangeModel& pcm,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~waterTRACE(){}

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
