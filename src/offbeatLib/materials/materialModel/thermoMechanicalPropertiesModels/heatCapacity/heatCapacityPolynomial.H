/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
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

Class
    Foam::heatCapacityPolynomial

Description
    The specific heat capacity [J/(kg K)] as a polynomial of the temperature
    T [K]:

        f(T) = sum_{i=0..n} a_i (T - T0)^i

    evaluated by Horner's scheme (polynomialProperty). The coefficients a_i
    are in SI units with T in K; with T0 = 273.15 K a correlation written in
    degrees Celsius is entered as it is. The model is selected in the
    heatCapacity sub-dictionary of the material:
    \verbatim
        heatCapacity
        {
            type    polynomial;
            coeffs  (450 0.28);
            T0      0;          // optional [K], default 0
        }
    \endverbatim

\mainauthor
    C. Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA)

SourceFiles
    heatCapacityPolynomial.C

\*---------------------------------------------------------------------------*/

#ifndef heatCapacityPolynomial_H
#define heatCapacityPolynomial_H

#include "heatCapacityModel.H"
#include "polynomialProperty.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class heatCapacityPolynomial Declaration
\*---------------------------------------------------------------------------*/

class heatCapacityPolynomial
:
    public heatCapacityModel
{
    // Private Data

        //- The polynomial of the temperature [J/(kg K)]
        const polynomialProperty poly_;


    // Private Member Functions

        //- No copy construct
        heatCapacityPolynomial(const heatCapacityPolynomial&) = delete;

        //- No copy assignment
        void operator=(const heatCapacityPolynomial&) = delete;


public:

    //- Runtime type information
    TypeName("polynomial");


    // Constructors

        //- Construct from mesh and the heatCapacity sub-dictionary
        heatCapacityPolynomial
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict,
            const word defaultModel
        );


    //- Destructor
    virtual ~heatCapacityPolynomial() = default;


    // Member Functions

        //- Set the specific heat capacity of the cells addr from their T
        virtual void correct
        (
            scalarField& sf,
            const scalarField& T,
            const labelList& addr
        ) const override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
