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
    Foam::radialWall

Description
    Wall of a channel resolved across its thickness: in every cell of the
    zone, a cylindrical shell from the inner radius Dh/2 to Dh/2 + t,
    divided into nCells radial cells, with diffusion, McNabb-Foster traps
    and decay:

        dc/dt + sum_i dCt_i/dt = (1/r) d/dr (r Dw dc/dr) - lambda (c + sum Ct)
        dCt_i/dt = k_i c (n_i - Ct_i) - p_i Ct_i - lambda Ct_i

    At the inner surface the flux from the medium crosses the mass transfer
    resistance and enters the wall in equilibrium with it (C/K = c/Kw); at
    the outer surface the wall meets the outside (see pipeWall). The wall
    holds an inventory, delays permeation and stores atoms in its traps.

    Each solver iteration linearises the traps of every node and the outer
    surface, and solves the radial system twice: for its own sources and
    for a unit concentration of the medium. The wall profile is then
    c = c_a + C c_b, so the uptake is exactly linear in C for the solve of
    the medium, and the wall follows the new C after it.

    The state of the wall (mobile and trapped concentrations) is written at
    every output time and read back on restart (serial or with the same
    decomposition; decomposePar does not split it).

Usage
    As pipeWall, plus:
    \verbatim
        nCells          15;             // radial cells across the wall
        material
        {
            ...
            traps
            {
                intrinsic
                {
                    density         6e25;       // [1/m3]
                    k0              1.9e-17;    // [m3/s]
                    Ek              0.16;       // [eV]
                    p0              1e13;       // [1/s]
                    Ep              0.5;        // [eV]
                }
            }
        }
    \endverbatim

SourceFiles
    radialWall.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef radialWall_H
#define radialWall_H

#include "pipeWall.H"
#include "scalarListIOList.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class radialWall Declaration
\*---------------------------------------------------------------------------*/

class radialWall
:
    public pipeWall
{
    // Private Data

        //- Number of radial cells
        const label nW_;

        //- Traps: density [1/m3], trapping k0 [m3/s] and Ek [eV],
        //  detrapping p0 [1/s] and Ep [eV]
        scalarList trapN_, trapK0_, trapEk_, trapP0_, trapEp_;

        //- Radial faces and cell volumes per unit length of the channel
        scalarList rFace_;
        scalarList Vw_;

        //- ln(r_b/r_a) between the inner surface, the cell centres and the
        //  outer surface: the conductance of a cylindrical shell per unit
        //  length is 2 pi Dw/ln(r_b/r_a), so the steady profile is exact
        //  at the cell centres for any number of cells
        scalarList lnRatio_;

        //- State of the wall in every cell of the zone: nW_ mobile
        //  concentrations, then nW_ trapped concentrations per trap
        scalarListIOList state_;

        //- State at the start of the time step
        List<scalarList> state0_;

        //- Linearised profile c = c_a + C c_b of every cell
        List<scalarList> ca_, cb_;

        //- Outer surface, linearised: flux out per unit length of a tube
        //  = gamma c_last - delta [1/m/s], c_last the last radial cell
        scalarField gamma_, delta_;

        //- Temperature of the last linearisation
        scalarField Tlast_;

        //- Inverse time step and decay constant of the last linearisation
        scalar rDeltaT_, lambda_;

        //- Time index of state0_
        label timeIndex_;

        //- Relative change of the mobile profile at the last update
        scalar change_;


    // Private Member Functions

        //- Number of traps
        label nTraps() const
        {
            return trapN_.size();
        }

        //- Trapped concentration of trap t for the mobile c, from the
        //  implicit Euler step of the trap equation, and its slope dCt/dc
        scalar trapped
        (
            const label t,
            const scalar T,
            const scalar Ct0,
            const scalar c,
            scalar& dCtdc
        ) const;

        //- Volume of the medium per unit length of a tube [m2]
        scalar mediumArea() const
        {
            return constant::mathematical::pi*sqr(rIn());
        }


public:

    //- Runtime type information
    TypeName("radialWall");


    // Constructors

        //- Construct from the name of the cell zone, the dictionary and the
        //  mesh
        radialWall
        (
            const word& name,
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~radialWall() = default;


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

        //- Update the wall for the solved concentration
        virtual void update(const scalarField& C);

        //- Relative change of the wall at the last update
        virtual scalar change() const
        {
            return change_;
        }

        //- Atoms in the wall, mobile and trapped, all processors
        virtual scalar inventory() const;

        //- Atoms leaving through the outer surface per unit time, all
        //  processors
        virtual scalar release() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
