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
    Foam::sigmaModel

Description
    Electrical conductivity sigma(T) [S/m] of an MHD region, a polynomial of
    the temperature:
    $$
        \sigma(T) = \sum_{i=0}^{7} a_i T^i
    $$
    with 1 to 8 coefficients a_0, a_1, ..., the entry sigmaCoeffs of
    constant/<region>/sigmaProperties (re-read when the file is modified);
    the missing ones are zero.
    sigma is evaluated in the cells and, from the boundary values of T, on
    the boundary faces. The field is registered as "sigma" and not written;
    the MHD boundary conditions look it up by name. Used by onePhaseMHD and
    electricalConduction.

    Reference: I. Morozov, Magnetohydrodynamic solver development for liquid
    metal fusion blanket simulation in foamForNuclear, MSc thesis, ETH Zürich,
    2026.

Usage
    constant/<region>/sigmaProperties:
    \verbatim
        sigmaCoeffs     (7.89e5);           // constant sigma
        sigmaCoeffs     (1.2e6 -600);       // linear in T: a_0, a_1
    \endverbatim

SourceFiles
    sigmaModel.C

\mainauthor
    Igor Morozov <igor.morozov@epfl.ch; igoryau@gmail.com>, EPFL (Switzerland);
    Giovanni Nervi <giovanni.nervi@epfl.ch>, EPFL (Switzerland)

\*---------------------------------------------------------------------------*/


#ifndef sigmaModel_H
#define sigmaModel_H

#include "IOdictionary.H"
#include "volFields.H"
#include "scalar.H"
#include "List.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class sigmaModel Declaration
\*---------------------------------------------------------------------------*/

class sigmaModel
:
    public IOdictionary
{
    // Private Data

        //- Electrical conductivity [S/m], registered as "sigma"
        volScalarField sigma_;

        //- Coefficients a_0 ... a_7 of the polynomial (sigmaCoeffs, padded
        //  with zeros)
        List<scalar> sigmaCoeffs_;


    // Private Member Functions

        //- Read sigmaCoeffs: 1 to 8 coefficients, padded with zeros to 8
        void readCoeffs();

public:

    // Constructors

        //- Construct from the mesh of the region: read sigmaProperties.
        //  sigma is 1 S/m until the first call of correct()
        sigmaModel
        (
            const fvMesh&
        );


    // Member Functions

        //- Evaluate sigma from the temperature, in the cells and on the
        //  boundary faces
        virtual void correct(const volScalarField& T);

        //- Re-read sigmaCoeffs when sigmaProperties has been modified
        bool read();

        //- Electrical conductivity [S/m]
        const volScalarField& sigma() const { return sigma_; }

        //- Electrical conductivity [S/m], non-const access
        volScalarField&       sigma()       { return sigma_; }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
