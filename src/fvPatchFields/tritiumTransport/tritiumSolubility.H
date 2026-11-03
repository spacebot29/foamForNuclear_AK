/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2026 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2606                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2026 OpenCFD Ltd.          |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::tritiumSolubility

Description
    Solubility of tritium in a material, read from the material dictionary
    (tritiumTransportProperties) of a region:

        C = K(T) p^n,    K(T) = KS0 exp(-ES/(kB T))

    with n = 1/2 for a metal (Sieverts' law, default) or n = 1 for a
    material that dissolves molecules (Henry's law). C always counts atoms:
    with Henry's law KS0 is given for atoms, twice the molecular constant.

    Dictionary entries:
    \verbatim
    KS0             1.83e24;        // [1/m3/Pa^n]
    ES              1.04;           // heat of solution [eV]
    solubilityLaw   sieverts;       // sieverts (default) or henry
    \endverbatim

SourceFiles
    tritiumSolubility.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef tritiumSolubility_H
#define tritiumSolubility_H

#include "scalarField.H"
#include "dictionary.H"
#include "objectRegistry.H"
#include "autoPtr.H"
#include "tritiumArrhenius.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class tritiumSolubility Declaration
\*---------------------------------------------------------------------------*/

class tritiumSolubility
{
    // Private Data

        //- Pre-exponential factor [1/m3/Pa^n]
        scalar K0_;

        //- Heat of solution [eV]
        scalar E_;

        //- Pressure exponent: 1/2 (Sieverts) or 1 (Henry)
        scalar n_;


public:

    // Constructors

        //- Construct from a material dictionary
        explicit tritiumSolubility(const dictionary& dict);

        //- Construct from the material dictionary registered on a mesh
        explicit tritiumSolubility(const objectRegistry& db);

        //- Return a clone
        autoPtr<tritiumSolubility> clone() const
        {
            return autoPtr<tritiumSolubility>::New(*this);
        }


    // Member Functions

        //- Pressure exponent n
        scalar exponent() const
        {
            return n_;
        }

        //- Solubility K(T) [1/m3/Pa^n]
        scalar K(const scalar T) const
        {
            return tritium::arrhenius(K0_, E_, T);
        }

        //- Solubility K(T) on a list of temperatures
        tmp<scalarField> K(const scalarField& T) const;

        //- Concentration in equilibrium with gas at pressure p [Pa]
        tmp<scalarField> concentration
        (
            const scalarField& T,
            const scalar p
        ) const;

        //- Face where a material (C = K p^n) meets a medium following the
        //  other law (c = Km p^nm): both are in equilibrium with the same
        //  pressure at the face, and the flux from the material cell,
        //  G (CP - Cf), enters the medium as Gm (cf - cm). Solved exactly
        //  in x = p^(1/2), a quadratic, it returns the face value Cf and
        //  its slope dCf/dCP
        static scalar mixedFace
        (
            const scalar G,
            const scalar K,
            const scalar n,
            const scalar Gm,
            const scalar Km,
            const scalar CP,
            const scalar cm,
            scalar& dCfdCP
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
