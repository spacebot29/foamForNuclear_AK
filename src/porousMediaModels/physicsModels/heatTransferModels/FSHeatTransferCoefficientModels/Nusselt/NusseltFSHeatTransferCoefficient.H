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
    Foam::FSHeatTransferCoefficientModels::Nusselt

Description
    Heat transfer coefficient for forced convective flows that is computed
    starting from the Nusselt, which is turn obtained via correlation in the
    form

    $$
        Nu = const + coeff \times Re^{expRe} Pr^{expPr} \left( \frac{T_w}{T_b} \right)^{expTc}
    $$

\vartable
    Re            | Reynolds number (superficial in two-phase) of the fluid
    Pr            | Prandtl number of the fluid
    T_w           | Wall temperature
    T_b           | Fluid bulk temperature
    const, coeff, expRe, expPr, expTc | Selectable constants
\endvartable

\par Options

    \table
        Property        | Description               | Req'd | Default value
        coeff           | Value of coeff            | yes   |
        const           | Value of const            | yes   |
        expRe           | Value of exp Reynolds     | yes   |
        expPr           | Value of exp Prandtl      | yes   |
        expTc           | Value of exp Tc           | no    | 0
    \endtable


Usage
    Example of mandatory dictionary entries:
    \verbatim
    <cellZoneName>
    {
        const   4;
        coeff   0.01;
        expRe   0.8;
        expPr   0.8;
    }
    \endverbatim

    Example using wall/fluid temperature ratio from:
    Walton 1992, (10) Wolf-McCarthy II
    \f$ Nu = 0.023 Re^{0.8} Pr^{0.4} \left( \frac{T_w}{T_b} \right)^{-0.3} \f$
    with Re = [7800; 1.55e6] and \f$ T_w/T_b \f$ = [1.5; 2.8]

    \verbatim
    <cellZoneName>
    {
        const   0;
        coeff   0.023;
        expRe   0.8;
        expPr   0.4;
        expTc   -0.3;
    }
    \endverbatim

SourceFiles
    NusseltFSHeatTransferCoefficient.C

\mainauthor Authors:
    Stefan Radman (sradman@pm.me / stefan.radman@epfl.ch)
    Thomas Guilbaud (thomas.guilbaud@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef NusseltFSHeatTransferCoefficient_H
#define NusseltFSHeatTransferCoefficient_H

#include "FSHeatTransferCoefficientModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace FSHeatTransferCoefficientModels
{

/*---------------------------------------------------------------------------*\
                           Class Nusselt Declaration
\*---------------------------------------------------------------------------*/

class Nusselt
:
    public FSHeatTransferCoefficientModel
{
private:

    //- Ref to Reynolds of pair
    const volScalarField& Re_;

    //- Fluid thermal conductivity
    const volScalarField& kappa_;

    //- Ref to Prandtl of fluid
    const volScalarField& Pr_;

    //- Ref to characteristic dimension of pair
    const volScalarField& Dh_;

    //- Ref to structure wall temperature
    const volScalarField& Twall_;

    //- Ref to fluid temperature
    const volScalarField& Tfluid_;

    //- Coefficient in Nu = A_ + B_*Re^(C_)*Pr^(D_)*(Twall/Tfluid)^(E_)
    const scalar A_;

    //- Coefficient in Nu = A_ + B_*Re^(C_)*Pr^(D_)*(Twall/Tfluid)^(E_)
    const scalar B_;

    //- Coefficient in Nu = A_ + B_*Re^(C_)*Pr^(D_)*(Twall/Tfluid)^(E_)
    const scalar C_;

    //- Coefficient in Nu = A_ + B_*Re^(C_)*Pr^(D_)*(Twall/Tfluid)^(E_)
    const scalar D_;

    //- Coefficient in Nu = A_ + B_*Re^(C_)*Pr^(D_)*(Twall/Tfluid)^(E_)
    const scalar E_;

    //- If C_ == D_, no need to do pow(Re, C_)*pow(Pr, D_), you can just do
    //  pow(Re*Pr, C_) which is faster. Re*Pr = Pe (Peclet)
    const bool usePeclet_;

public:

    TypeName("NusseltReynoldsPrandtlPower");

    //- Constructors

        //- Construct for a fluid-structure pair
        Nusselt
        (
            const FSPair& pair,
            const dictionary& dict,
            const objectRegistry& objReg
        );

        //- Destructor
        virtual ~Nusselt(){}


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
