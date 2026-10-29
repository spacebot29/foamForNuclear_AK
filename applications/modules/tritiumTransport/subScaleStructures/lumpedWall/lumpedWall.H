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
    Foam::lumpedWall

Description
    Wall of a channel in steady permeation: no inventory, everything taken
    up from the medium leaves to the outside. The flux J through the wall
    [1/m2/s] crosses three resistances in series, the mass transfer in the
    medium, diffusion across the wall and the outer surface:

        J = (C/K - c_o/Kw)/R,  R = 1/(k K) + t/(Dw Kw)

    with C the concentration of the medium and K its solubility, k the
    mass transfer coefficient, t, Dw and Kw the thickness, diffusivity and
    solubility of the wall, and c_o the concentration at the outer surface:
    c_o = Kw sqrt(p) with a gas outside (sieverts), or the root of
    J = Kr c_o^2 - Kd p with recombination. The uptake is q = (4/Dh) J.

    For transients in the wall (inventory, trapping, time lag) use
    radialWall.

Usage
    See pipeWall; no further keywords.

SourceFiles
    lumpedWall.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef lumpedWall_H
#define lumpedWall_H

#include "pipeWall.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class lumpedWall Declaration
\*---------------------------------------------------------------------------*/

class lumpedWall
:
    public pipeWall
{
    // Private Member Functions

        //- Flux through the wall J [1/m2/s] and dJ/dC at concentration C
        void flux
        (
            const scalar C,
            const scalar T,
            const scalar k,
            scalar& J,
            scalar& dJdC
        ) const;


public:

    //- Runtime type information
    TypeName("lumpedWall");


    // Constructors

        //- Construct from the name of the cell zone, the dictionary and the
        //  mesh
        lumpedWall
        (
            const word& name,
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~lumpedWall() = default;


    // Member Functions

        //- Linearise the uptake around C
        virtual void linearise
        (
            const scalarField& C,
            const scalarField& T,
            const scalarField& magU,
            const scalarField& D,
            const scalar rDeltaT,
            const scalar lambda
        );

        //- Uptake for the solved concentration
        virtual void update(const scalarField& C);

        //- In steady permeation the release equals the uptake
        virtual scalar release() const
        {
            return uptake();
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
