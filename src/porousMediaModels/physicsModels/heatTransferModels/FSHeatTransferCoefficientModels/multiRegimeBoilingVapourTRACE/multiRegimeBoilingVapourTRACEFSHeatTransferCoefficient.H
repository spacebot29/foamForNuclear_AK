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
    Foam::FSHeatTransferCoefficientModels::multiRegimeBoilingVapourTRACE

Description
    Heat transfer coefficient for the transition Boiling Regime and the
    POST CHF Regimes (vapour side). It uses the correlations from TRACE.

\mainauthor
    Stefan Radman (sradman@pm.me / stefan.radman@epfl.ch)
    Gauthier Lazare (gauthier.lazare@gmail.com)

SourceFiles
    multiRegimeBoilingVapourTRACEFSHeatTransferCoefficient.C

\*---------------------------------------------------------------------------*/

#ifndef multiRegimeBoilingVapourTRACEFSHeatTransferCoefficient_H
#define multiRegimeBoilingVapourTRACEFSHeatTransferCoefficient_H

#include "FSHeatTransferCoefficientModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class FFPair;

namespace FSHeatTransferCoefficientModels
{

/*---------------------------------------------------------------------------*\
                           Class multiRegimeBoilingVapourTRACE Declaration
\*---------------------------------------------------------------------------*/

class multiRegimeBoilingVapourTRACE
:
    public FSHeatTransferCoefficientModel
{
private:

    //- Ref to pressure
    const volScalarField& p_;

    //- Ref to wall temperature
    const volScalarField& Tw_;

    // - Boolean values to know if we are after or before CHF
    const volScalarField& CHFBool_;

    // - Weighted fraction for the transition boiling
    const volScalarField& wfTB_;

    //- Temperature of the Leidenfrost model
    const volScalarField& TLF_;

    //- Ptr to FFPair (breaking encapsulation as usual)
    mutable const FFPair* FFPairPtr_;

    //- Annular Flow heat transfer coefficient
    autoPtr<FSHeatTransferCoefficientModel> htcAFPtr_;


public:

    TypeName("multiRegimeBoilingVapourTRACE");

    //- Constructors

        //- Construct for a fluid-structure pair
        multiRegimeBoilingVapourTRACE
        (
            const FSPair& pair,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~multiRegimeBoilingVapourTRACE(){}


    //- Member Functions

        //- Heat transfer coefficient
        virtual scalar value(const label& celli) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace FSHeatTransferCoefficientModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //