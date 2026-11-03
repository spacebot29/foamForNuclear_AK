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
    Foam::pebbleBed

Description
    Bed of spherical pebbles in the medium of a cell zone (e.g. the breeder
    or multiplier pebbles of a pebble bed blanket, with the purge gas as
    the medium). The pebbles, of diameter d, fill the fraction phi of the
    volume of the bed; every pebble is resolved along its radius in nCells
    uniform cells, with diffusion, McNabb-Foster traps, decay and a source:

        dc/dt + sum_i dCt_i/dt = (1/r^2) d/dr (r^2 Dp dc/dr)
                                 - lambda (c + sum Ct) + S
        dCt_i/dt = k_i c (n_i - Ct_i) - p_i Ct_i - lambda Ct_i

    S [1/m3/s] is the source per unit volume of pebble (e.g. the tritium
    bred in a lithium ceramic), the field tritiumSource.<zone> of the
    region: zero unless given in 0/<region> or mapped from another region
    (e.g. the tritium production of a neutronics region). The source of
    the bed is phi S per unit volume.

    The pebbles exchange tritium with the medium through their surface,
    6 phi/d per unit volume of the bed. The flux crosses the mass transfer
    resistance in the medium, k = Sh D/d, with the Sherwood number

        Sh = a + b Re^m Sc^n,  Re = |U| d/nu,  Sc = nu/D

    (e.g. Wakao and Funazkri: a = 2, b = 1.1, m = 0.6, n = 1/3) and leaves
    the pebble in equilibrium with the medium at the same pressure. The
    pebble material has its own solubility (Sieverts or Henry, as in the
    material dictionary); with the other law in the medium the surface is
    solved exactly for the current state and linearised in it.

    The medium fills the rest of the cell, alpha = 1 - phi on the cells of
    the zone (see tritiumTransport); |U| above is the superficial speed,
    alpha times the interstitial one.

    The pebbles take the temperature of the medium. They have no outside:
    what they release goes to the medium, as a negative uptake into_<zone>
    in the balance of the region, and release_<zone> is zero.

    Each solver iteration linearises the traps and the surface and solves
    the radial system of every cell twice, for the sources of the pebble
    and for a unit concentration of the medium, so the uptake is exactly
    linear in C for the solve of the medium. The conductance between radial
    cells is the one of a spherical shell, 4 pi Dp/(1/r_a - 1/r_b), exact
    for the steady profile without source.

    The state of the pebbles (mobile and trapped concentrations) is written
    at every output time and read back on restart (serial or with the same
    decomposition; decomposePar does not split it).

Usage
    \verbatim
    breeder                             // cell zone of the region
    {
        type            pebbleBed;
        diameter        1e-3;           // [m]
        volumeFraction  0.63;           // pebble volume / bed volume
        nCells          10;             // radial cells in a pebble
        massTransfer
        {
            a               2;
            b               1.1;
            m               0.6;
            n               0.333;
        }
        nu              1e-4;           // [m2/s], Function1 of T
        material
        {
            D0              1e-7;       // [m2/s]
            ED              1;          // [eV]
            KS0             1e22;       // [1/m3/Pa^n]
            ES              0;          // [eV]
            solubilityLaw   sieverts;   // sieverts (default) or henry
            traps                       // optional, as in radialWall
            {
            }
        }
    }
    \endverbatim

    Source: 0/<region>/tritiumSource.breeder [1/m3/s] per unit volume of
    pebble, or a mapping from another region:
    \verbatim
    mappings
    {
        breederTritium
        {
            neutroRegion
            {
                sourceFields    (tritiumProduction);
                targetFields    (tritiumSource.breeder);
            }
        }
    }
    \endverbatim

SourceFiles
    pebbleBed.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef pebbleBed_H
#define pebbleBed_H

#include "subScaleStructure.H"
#include "tritiumSolubility.H"
#include "Function1.H"
#include "scalarListIOList.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class pebbleBed Declaration
\*---------------------------------------------------------------------------*/

class pebbleBed
:
    public subScaleStructure
{
    // Private Data

        //- Pebble diameter [m]
        const scalar d_;

        //- Volume fraction of the bed filled by pebbles
        const scalar phi_;

        //- Number of radial cells in a pebble
        const label nP_;

        //- Sherwood number Sh = a + b Re^m Sc^n
        scalar shA_, shB_, shM_, shN_;

        //- Kinematic viscosity of the medium [m2/s], function of T
        autoPtr<Function1<scalar>> nu_;

        //- Solubility of the medium, from the properties of the region
        const tritiumSolubility Kmedium_;

        //- Pebble diffusivity [m2/s]
        scalar Dp0_, EDp_;

        //- Solubility of the pebble material
        autoPtr<tritiumSolubility> Kpebble_;

        //- Traps: density [1/m3], trapping k0 [m3/s] and Ek [eV],
        //  detrapping p0 [1/s] and Ep [eV]
        scalarList trapN_, trapK0_, trapEk_, trapP0_, trapEp_;

        //- Source per unit volume of pebble [1/m3/s], field
        //  tritiumSource.<zone> of the region: zero unless read from 0/
        //  or mapped from another region
        volScalarField source_;

        //- Radial faces and cell volumes of a pebble
        scalarList rFace_;
        scalarList Vp_;

        //- 1/r_a - 1/r_b between the cell centres and the surface: the
        //  conductance of a spherical shell is 4 pi Dp/(1/r_a - 1/r_b)
        scalarList rInvDiff_;

        //- State of the pebbles in every cell of the zone: nP_ mobile
        //  concentrations, from the centre, then nP_ trapped
        //  concentrations per trap
        scalarListIOList state_;

        //- State at the start of the time step
        List<scalarList> state0_;

        //- Linearised profile c = c_a + C c_b of every cell
        List<scalarList> ca_, cb_;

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

        //- Number of pebbles per unit volume of the bed [1/m3]
        scalar pebbleDensity() const
        {
            return phi_/(constant::mathematical::pi*pow3(d_)/6);
        }

        //- Mass transfer coefficient in the medium [m/s]
        scalar massTransfer
        (
            const scalar T,
            const scalar magU,
            const scalar D
        ) const;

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


public:

    //- Runtime type information
    TypeName("pebbleBed");


    // Constructors

        //- Construct from the name of the cell zone, the dictionary and the
        //  mesh
        pebbleBed
        (
            const word& name,
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~pebbleBed() = default;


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

        //- Update the pebbles for the solved concentration
        virtual void update(const scalarField& C);

        //- Relative change of the pebbles at the last update
        virtual scalar change() const
        {
            return change_;
        }

        //- Atoms in the pebbles, mobile and trapped, all processors
        virtual scalar inventory() const;

        //- The pebbles have no outside: zero
        virtual scalar release() const
        {
            return 0;
        }

        //- Add the volumeFraction of the pebbles on the cells of the zone
        virtual void addVolumeFraction(scalarField& fraction) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
