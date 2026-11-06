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
    Foam::conductivityPolynomial

Description
    The thermal conductivity [W/(m K)] as a polynomial of the temperature
    T [K]:

        f(T) = sum_{i=0..n} a_i (T - T0)^i

    evaluated by Horner's scheme (polynomialProperty). The coefficients a_i
    are in SI units with T in K; with T0 = 273.15 K a correlation written in
    degrees Celsius is entered as it is. The model is selected in the
    conductivity sub-dictionary of the material:
    \verbatim
        conductivity
        {
            type    polynomial;
            coeffs  (22 0.0105);
            T0      0;          // optional [K], default 0
        }
    \endverbatim

\mainauthor
    C. Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA)

SourceFiles
    conductivityPolynomial.C

\*---------------------------------------------------------------------------*/

#ifndef conductivityPolynomial_H
#define conductivityPolynomial_H

#include "conductivityModel.H"
#include "polynomialProperty.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class conductivityPolynomial Declaration
\*---------------------------------------------------------------------------*/

class conductivityPolynomial
:
    public conductivityModel
{
    // Private Data

        //- The polynomial of the temperature [W/(m K)]
        const polynomialProperty poly_;


    // Private Member Functions

        //- No copy construct
        conductivityPolynomial(const conductivityPolynomial&) = delete;

        //- No copy assignment
        void operator=(const conductivityPolynomial&) = delete;


public:

    //- Runtime type information
    TypeName("polynomial");


    // Constructors

        //- Construct from mesh and the conductivity sub-dictionary
        conductivityPolynomial
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const dictionary& baseDict,
            const word defaultModel
        );


    //- Destructor
    virtual ~conductivityPolynomial() = default;


    // Member Functions

        //- Set the thermal conductivity of the cells addr from their T
        virtual void correct
        (
            scalarField& sf,
            const scalarField& T,
            const labelList& addr
        ) override;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
