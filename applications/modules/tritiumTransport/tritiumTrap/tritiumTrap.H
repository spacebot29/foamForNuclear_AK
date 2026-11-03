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
    Foam::tritiumTrap

Description
    One type of trap (lattice defect) that captures mobile tritium, after
    McNabb and Foster:

        dCt/dt = k Cm (n - Ct) - p Ct - lambda Ct

        k = k0 exp(-Ek/(kB T))      trapping rate [m3/s]
        p = p0 exp(-Ep/(kB T))      detrapping rate [1/s]

    with Ct the trapped and Cm the mobile concentration, n the trap density
    and lambda the decay constant.

    Implicit Euler gives Ct as a function of Cm in each cell, which is
    linearised around the last Cm (Newton),

        Ct = a + b Cm

    and used by the mobile equation to treat trapping implicitly. Because
    Ct is then computed from the same a and b, the tritium leaving the
    mobile phase equals the tritium entering the trap at every iteration.

    Optionally the trap density grows with displacement damage and anneals:

        dn/dt = eta phi (1 - n/nMax) - A n,     A = A0 exp(-EA/(kB T))

    with phi the damage rate [dpa/s] and eta the traps created per dpa.

    Dictionary (one sub-dictionary of 'traps' per trap type):
    \verbatim
    vacancy
    {
        density         6.3e24;         // [1/m3], or a 0/n_vacancy file
        k0              8.4e-17;        // [m3/s]
        Ek              0;              // [eV]
        p0              1.9e13;         // [1/s]
        Ep              1.4;            // [eV]

        damage                          // optional
        {
            eta             1e23;       // [1/m3/dpa]
            densityMax      1e25;       // [1/m3]
            A0              0;          // [1/s]
            EA              0;          // [eV]
        }
    }
    \endverbatim

    Fields: Ct_<name> (trapped concentration) and n_<name> (trap density,
    written only when it evolves).

SourceFiles
    tritiumTrap.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef tritiumTrap_H
#define tritiumTrap_H

#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class tritiumTrap Declaration
\*---------------------------------------------------------------------------*/

class tritiumTrap
{
    // Private Data

        //- Name of the trap type
        word name_;

        //- Trapping rate pre-exponential factor [m3/s] and energy [eV]
        scalar k0_;
        scalar Ek_;

        //- Detrapping rate pre-exponential factor [1/s] and energy [eV]
        scalar p0_;
        scalar Ep_;

        //- Traps created per dpa [1/m3]; zero without damage
        scalar eta_;

        //- Trap density at damage saturation [1/m3]
        scalar densityMax_;

        //- Annealing rate pre-exponential factor [1/s] and energy [eV]
        scalar A0_;
        scalar EA_;

        //- Trap density [1/m3]
        volScalarField n_;

        //- Trapped concentration [1/m3]
        volScalarField Ct_;

        //- Linearised trap equation, Ct = a + b*Cm
        scalarField a_;
        scalarField b_;


public:

    // Constructors

        //- Construct from name, dictionary and mesh
        tritiumTrap
        (
            const word& name,
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- No copy construct
        tritiumTrap(const tritiumTrap&) = delete;


    // Member Functions

        //- Name of the trap type
        const word& name() const
        {
            return name_;
        }

        //- Trapped concentration [1/m3]
        const volScalarField& trapped() const
        {
            return Ct_;
        }

        //- True if the trap density changes in time
        bool evolving() const
        {
            return eta_ > 0 || A0_ > 0;
        }

        //- Advance the trap density over one time step (rDeltaT = 0: steady)
        void updateDensity
        (
            const scalarField& T,
            const scalarField& damageRate,
            const scalar rDeltaT
        );

        //- Linearise the trap equation around the mobile concentration Cm
        void linearise
        (
            const scalarField& T,
            const scalarField& Cm,
            const scalar rDeltaT,
            const scalar lambda
        );

        //- Add the trapping sink of the mobile equation: implicit
        //  coefficient Sp [1/s] and explicit source Su [1/m3/s], per unit
        //  volume of the cell (the traps are in the medium, the fraction
        //  alpha of the cell)
        void addSink
        (
            scalarField& Sp,
            scalarField& Su,
            const scalarField& alpha,
            const scalar rDeltaT,
            const scalar lambda
        ) const;

        //- Update the trapped concentration from the new mobile one
        void update(const volScalarField& Cm);


    // Member Operators

        //- No copy assignment
        void operator=(const tritiumTrap&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
