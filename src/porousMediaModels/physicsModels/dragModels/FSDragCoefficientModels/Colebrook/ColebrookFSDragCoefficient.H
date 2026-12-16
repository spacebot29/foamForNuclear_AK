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
    Foam::FSDragCoefficientModels::Colebrook

Description
    Drag coefficient in the form $f_d = ( A \log_{10}(Re) + B )^C$

    $$
        f_d = ( coeff \times \log_{10}(Re) + const )^{exp} \\
	    K_d = 0.5 f_d \frac{\alpha \rho |U|}{D_h}
    $$

\vartable
    Re      | Reynolds number (superficial in two-phase) of the fluid
    coeff, const, exp | Selectable constants
\endvartable

\par Options

    \table
        Property        | Description               | Req'd | Default value
        coeff           | Value of coeff            | yes   |
        exp             | Value of exp              | yes   |
        const           | Value of const            | yes   |
    \endtable

Usage
    Example of mandatory dictionary entries (with these coefficients, this
    is the Filonenko correlation f = (1.82 log10(Re) - 1.64)^-2):

    \verbatim
    <cellZoneName>
    {
        type    Colebrook;
        coeff   1.82;
        const   -1.64;
        exp     -2.0;
    }
    \endverbatim

SourceFiles
    ColebrookFSDragCoefficient.C

\mainauthor Author:
    Thomas Guilbaud (thomas.guilbaud@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef Colebrook_H
#define Colebrook_H

#include "FSDragCoefficientModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Forward declarations
class FSPair;

namespace FSDragCoefficientModels
{

/*---------------------------------------------------------------------------*\
                           Class Colebrook Declaration
\*---------------------------------------------------------------------------*/

class Colebrook
:
    public FSDragCoefficientModel
{
private:

    scalar coeff_;

    scalar const_;

    scalar exp_;

public:

    TypeName("Colebrook");

    //- Constructors

        //- Construct for a fluid-structure pair
        Colebrook
        (
            const FSPair& pair,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~Colebrook(){}


    //- Member Functions

        //- Drag coefficient
        virtual scalar value(const label& celli) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace FSDragCoefficientModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
