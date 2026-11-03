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
    Foam::pipeWall

Description
    Base of the sub-scale walls of a channel: the medium flows in the cells
    of the zone, inside tubes of hydraulic diameter Dh (a bundle of tubes
    if the cells hold several), whose walls of thickness t separate it from
    the outside. The tubes and walls fill the volumeFraction of the cells
    (default zero), the medium the rest, alpha = 1 - volumeFraction. The
    wetted area per unit volume of the medium is 4/Dh, 4 alpha/Dh per unit
    volume of the cell; |U| is the interstitial speed, the superficial one
    divided by alpha.

    What the wall models share:

    - mass transfer in the medium, k = Sh D/Dh, with the Sherwood number

          Sh = a + b Re^m Sc^n,  Re = |U| Dh/nu,  Sc = nu/D

      (D the molecular diffusivity of the region, nu the kinematic
      viscosity of the medium);
    - the wall material: Arrhenius diffusivity and Sieverts solubility;
    - at the inner surface the medium and the wall are in equilibrium
      with the same pressure, C/K = c/Kw (Sieverts in both);
    - the outside: a gas at pressure p in equilibrium with the wall
      (sieverts), or recombination of the atoms at the outer surface,
      flux Kr c^2 - Kd p with Kd = Kr Kw^2 (equilibrium with p).

    The wall takes the temperature of the medium.

Usage
    \verbatim
    hotLeg
    {
        type            radialWall;     // or lumpedWall
        Dh              0.05;           // [m]
        thickness       0.003;          // [m]
        volumeFraction  0.6;            // tubes and walls, default 0
        massTransfer
        {
            a               0;
            b               0.023;
            m               0.8;
            n               0.4;
        }
        nu              1.4e-7;         // [m2/s], Function1 of T
        material
        {
            D0              1.38e-6;    // [m2/s]
            ED              0.596;      // [eV]
            KS0             3.97e23;    // [1/m3/Pa^0.5]
            ES              0.142;      // [eV]
        }
        outside
        {
            type            sieverts;   // or recombination (Kr0, Er)
            pressure        0;          // [Pa], Function1 of time
        }
    }
    \endverbatim

SourceFiles
    pipeWall.C

\mainauthor
    Giovanni Nervi (giovanni.nervi@epfl.ch)

\*---------------------------------------------------------------------------*/

#ifndef pipeWall_H
#define pipeWall_H

#include "subScaleStructure.H"
#include "tritiumSolubility.H"
#include "Function1.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class pipeWall Declaration
\*---------------------------------------------------------------------------*/

class pipeWall
:
    public subScaleStructure
{
public:

    //- Condition at the outer surface of the wall
    enum class outsideType
    {
        sieverts,
        recombination
    };


protected:

    // Protected Data

        //- Hydraulic diameter of the channel [m]
        const scalar Dh_;

        //- Wall thickness [m]
        const scalar thickness_;

        //- Volume fraction of the cells of the zone filled by the tubes and
        //  walls
        const scalar volumeFraction_;

        //- Sherwood number Sh = a + b Re^m Sc^n
        scalar shA_, shB_, shM_, shN_;

        //- Kinematic viscosity of the medium [m2/s], function of T
        autoPtr<Function1<scalar>> nu_;

        //- Solubility of the medium, from the properties of the region
        const tritiumSolubility Kmedium_;

        //- Wall diffusivity [m2/s] and solubility [1/m3/Pa^0.5]
        scalar Dw0_, EDw_;
        scalar Kw0_, EKw_;

        //- Outer surface
        outsideType outside_;
        autoPtr<Function1<scalar>> pOut_;
        scalar Kr0_, Er_;


    // Protected Member Functions

        //- Mass transfer coefficient in the medium [m/s]
        scalar massTransfer
        (
            const scalar T,
            const scalar magU,
            const scalar D
        ) const;

        //- Wall diffusivity at T
        scalar Dw(const scalar T) const;

        //- Wall solubility at T
        scalar Kw(const scalar T) const;

        //- Recombination coefficient at the outer surface at T [m4/s]
        scalar Kr(const scalar T) const;

        //- Gas pressure outside [Pa]
        scalar pOut() const;

        //- Inner radius of the tubes [m]
        scalar rIn() const
        {
            return 0.5*Dh_;
        }


public:

    //- Runtime type information
    TypeName("pipeWall");


    // Constructors

        //- Construct from the name of the cell zone, the dictionary and the
        //  mesh
        pipeWall
        (
            const word& name,
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~pipeWall() = default;


    // Member Functions

        //- Add the volumeFraction of the tubes and walls on the cells of
        //  the zone
        virtual void addVolumeFraction(scalarField& fraction) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
