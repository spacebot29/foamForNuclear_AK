/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2506                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::homologousPumpModel

Description
    Four-quadrant homologous pump model following the TRACE V5.0 formulation
    (TRACE Theory Manual, Chapter 10).

    Pump head is computed from dimensionless homologous curves:

        h = H / H_R,  q = Q / Q_R,  omega = Omega / Omega_R

    where H_R, Q_R, Omega_R are the rated head, volumetric flow, and angular
    speed supplied by the user.

    Four curve segments handle all operating quadrants (TRACE Table 10-1):

        Seg 1 (Omega > 0, |q/omega| <= 1): h/omega^2 = f(q/omega)
        Seg 2 (q > 0,     |q/omega| >  1): h/q^2     = f(omega/q)
        Seg 3 (q < 0,     |q/omega| >  1): h/q^2     = f(omega/q)
        Seg 4 (Omega < 0, |q/omega| <= 1): h/omega^2 = f(q/omega)

    The pump speed can be:
      - constant (omega0)
      - time-varying via a speedTable
      - dynamically integrated by an optional 'inertia' sub-dict (pump coastdown)

    Table data is provided inline in the dict as lists of (x y) pairs.

Usage
    \table
        Property    | Description                       | Required | Default
        type        | homologous                         | yes      |
        QR          | rated volumetric flow [m3/s]      | yes      |
        HR          | rated head [m]                    | yes      |
        omegaR      | rated angular speed [rad/s]       | yes      |
        omega0      | initial/constant speed [rad/s]    | yes      |
        speedTable  | speed vs time table               | no       |
        seg1Head    | table (x y) for segment 1        | yes      |
        seg2Head    | table (x y) for segment 2        | yes      |
        seg3Head    | table (x y) for segment 3        | yes      |
        seg4Head    | table (x y) for segment 4        | yes      |
        trip        | sub-dict for trip + coastdown     | no       |
    \endtable

    The optional 'trip' sub-dict selects a pumpTripModel (type 'time' or
    'coded') and may contain a nested 'inertia' sub-dict for the coastdown
    ODE.  If 'inertia' is absent the pump stops instantly at trip.

    Example:
    \verbatim
    pump
    {
        type        homologous;

        QR          0.5;       // m3/s
        HR          30.0;      // m
        omegaR      157.0;     // rad/s
        omega0      157.0;     // rad/s — initial/constant speed

        // Optional: prescribe speed history (overrides omega0)
        // speedTable  table ((0 157)(5 100)(10 0));

        // Head homologous curves — (x y) pairs in ascending x order
        seg1Head    ((-1.0 1.2)(0.0 1.05)(1.0 0.5));
        seg2Head    ((-1.0 0.8)(0.0 0.6)(1.0 0.3));
        seg3Head    ((-1.0 -0.3)(0.0 -0.6)(1.0 -0.8));
        seg4Head    ((-1.0 0.5)(0.0 1.05)(1.0 1.2));

        // Optional trip model — time-based:
        // trip
        // {
        //     type     time;
        //     tripTime 5.0;
        //     inertia { ... }
        // }

        // Optional trip model — coded:
        // trip
        // {
        //     type coded;
        //     name myTrip;
        //     code #{ tripped = (max(mesh_.lookupObject<volScalarField>("T")).value() > 900); #};
        //     inertia { ... }
        // }
    }
    \endverbatim

SourceFiles
    homologousPumpModel.C

\*---------------------------------------------------------------------------*/

#ifndef homologousPumpModel_H
#define homologousPumpModel_H

#include "pumpModel.H"
#include "pumpTripModel.H"
#include "pumpInertiaModel.H"
#include "Function1.H"
#include "scalarField.H"
#include "Tuple2.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class homologousPumpModel Declaration
\*---------------------------------------------------------------------------*/

class homologousPumpModel
:
    public pumpModel
{
    // Private data

        // Rated conditions
        scalar      QR_;        // rated volumetric flow [m3/s]
        scalar      HR_;        // rated head [m]
        scalar      omegaR_;    // rated angular speed [rad/s]

        // Current pump angular speed [rad/s]
        scalar      omega_;

        // Speed source (optional time table; overrides constant omega_)
        autoPtr<Function1<scalar>> speedTable_;

        // Homologous head tables [4 segments]:
        //   seg 1 & 4 (index 0,3): x = q/omega, y = h/omega^2
        //   seg 2 & 3 (index 1,2): x = omega/q, y = h/q^2
        scalarField headX_[4];
        scalarField headY_[4];

        // Trip condition model (time-based or coded) — nullptr if no trip
        autoPtr<pumpTripModel> tripModel_;

        // Latch: once true the pump has been tripped and stays tripped
        bool tripped_;

        // Optional coastdown ODE — nullptr means instant stop at trip
        autoPtr<pumpInertiaModel> inertia_;

        // Last dimensionless flow — stored in pumpHead, used in correct()
        scalar lastQ_norm_;


    // Private Member Functions

        //- Parse a "(x0 y0)(x1 y1)..." table entry into separate x/y fields
        static void parseTable
        (
            const dictionary& dict,
            const word& keyword,
            scalarField& xVals,
            scalarField& yVals
        );

        //- Linear interpolation with fixed (clamped) out-of-bounds handling
        static scalar interpolateCurve
        (
            const scalarField& xVals,
            const scalarField& yVals,
            scalar x
        );

        //- Instance wrapper; calls the public static overload
        scalar evaluateHead
        (
            scalar q_norm,
            scalar omega_norm
        ) const;

public:

    TypeName("homologous");


    // Static Member Functions

        //- Four-quadrant head dispatch (TRACE Table 10-1).
        //  Takes the four head tables explicitly — usable without a class
        //  instance, e.g. in unit tests.
        //  headX[s], headY[s] are the abscissa / ordinate of segment s (0–3).
        static scalar evaluateHead
        (
            const scalarField headX[4],
            const scalarField headY[4],
            scalar q_norm,
            scalar omega_norm
        );


    // Constructors

        homologousPumpModel
        (
            const fvPatch& patch,
            const dictionary& dict
        );

        //- Copy constructor: deep-copies inertia_ to avoid autoPtr pointer steal
        homologousPumpModel(const homologousPumpModel& other);

        virtual ~homologousPumpModel() = default;


    // Member Functions

        virtual autoPtr<pumpModel> clone() const
        {
            return autoPtr<pumpModel>(new homologousPumpModel(*this));
        }

        virtual scalar pumpHead
        (
            scalar volFlow,
            scalar rhoMean,
            scalar magG
        );

        //- Advance pump speed (speed table or inertia ODE)
        virtual void correct(scalar dt);

        virtual scalar omega() const { return omega_; }

        virtual void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
