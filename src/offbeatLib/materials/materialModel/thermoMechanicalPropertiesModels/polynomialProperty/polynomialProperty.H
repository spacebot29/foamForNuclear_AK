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
    Foam::polynomialProperty

Description
    Polynomial of the temperature shared by the property models of type
    polynomial (conductivity, heatCapacity, density, YoungModulus,
    PoissonRatio and emissivity):

        f(T) = sum_{i=0..n} a_i (T - T0)^i

    evaluated by Horner's scheme. The coefficients are in SI units with T and
    T0 in K: a_i has the unit of the property divided by K^i. A correlation
    written in degrees Celsius is entered with T0 = 273.15 K.

    It is read from the sub-dictionary of the property in the material
    dictionary, named after the property:
    \verbatim
        conductivity
        {
            type    polynomial;
            coeffs  (22 0.0105);    // a0 a1 ..., SI units, T in K
            T0      0;              // optional [K], default 0
        }
    \endverbatim

    An empty coeffs list, or the model given without its sub-dictionary,
    stops the run with a FatalIOError.

\mainauthor
    C. Fiorina <carlo.fiorina@tamu.edu>, Texas A&M University (USA)

SourceFiles
    polynomialProperty.C

\*---------------------------------------------------------------------------*/

#ifndef polynomialProperty_H
#define polynomialProperty_H

#include "dictionary.H"
#include "scalarList.H"
#include "scalarField.H"
#include "labelList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class polynomialProperty Declaration
\*---------------------------------------------------------------------------*/

class polynomialProperty
{
    // Private Data

        //- Coefficients a_i of the powers of (T - T0), SI units, T in K
        scalarList coeffs_;

        //- Temperature about which the polynomial is written [K]
        scalar T0_;


public:

    // Constructors

        //- Construct from the sub-dictionary of the property; property is
        //  the name that sub-dictionary must have (e.g. conductivity)
        polynomialProperty(const dictionary& dict, const word& property);


    // Member Functions

        //- The coefficients a_i
        const scalarList& coeffs() const noexcept
        {
            return coeffs_;
        }

        //- The temperature T0 [K]
        scalar T0() const noexcept
        {
            return T0_;
        }

        //- Value of the polynomial at the temperature T [K], by Horner's
        //  scheme: a single coefficient is returned unchanged
        inline scalar value(const scalar T) const
        {
            const scalar x = T - T0_;

            label i = coeffs_.size() - 1;
            scalar f = coeffs_[i];

            while (i > 0)
            {
                --i;
                f = f*x + coeffs_[i];
            }

            return f;
        }

        //- Set sf to the value of the polynomial at T in the cells addr
        void evaluate
        (
            scalarField& sf,
            const scalarField& T,
            const labelList& addr
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
