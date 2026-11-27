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
    Foam::oscillationRelaxation

Description
    Relaxation of a list of values that a fixed-point loop updates once per
    outer iteration (e.g. one value per fuel slice), for values that flip
    back and forth instead of converging. Example: the friction capacity of a
    slice is high while the slice is in contact, the axial friction force
    shrinks the cladding radius (Poisson effect), the contact opens, the
    capacity drops to zero, the radius comes back, and so on.

    Each call of relax() compares, for each entry, the change asked for
    (new value - value used last time) with the change of the previous call:
    - same sign: the entry converges normally and the new value is used as it
      is, so a value that converges in one direction is never slowed down;
    - opposite sign (the entry reversed): from then on only a fraction omega
      of the change is applied. omega comes from the last two changes (Aitken):
      omega = -omega_prev*r_prev/(r - r_prev), limited to 0.05-1. Example:
      changes +10 then -8 give omega 0.56, about where the swing settles.
    - optional bisection (nFree >= 0): an entry that has reversed more than
      nFree times takes the middle of two bounds. A change asked upward makes
      the current value a lower bound, one asked downward an upper bound. A
      value that jumps between two fixed levels (e.g. a contact state 0/1)
      then settles where the asked direction reverses. If the bounds close
      (narrower than minWidth_) while a change is still asked for, the bound
      on that side is dropped and the asked value used.

    reset() (start of each time step) uses every entry as it is again.
    residual() gives the largest change still asked for by a relaxed entry;
    the caller adds it to its convergence check, so the loop does not stop
    while a relaxed entry is still moving. Not run-time selectable: the
    options are read and documented by the class that uses it.

\mainauthor
    A. Scolaro - PSI (Paul Scherrer Institut, Switzerland), alessandro.scolaro@psi.ch

SourceFiles
    oscillationRelaxation.C

\date
    November 2026

\*---------------------------------------------------------------------------*/

#ifndef oscillationRelaxation_H
#define oscillationRelaxation_H

#include "scalarField.H"
#include "tmp.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class oscillationRelaxation Declaration
\*---------------------------------------------------------------------------*/

class oscillationRelaxation
{
    // Private data

        //- Values returned by the last call
        scalarField used_;

        //- Change asked for in the last call
        scalarField change_;

        //- Relaxation factor of each entry
        scalarField factor_;

        //- Reversals of each entry since the last reset
        labelList nReversals_;

        //- Lower and upper bound of each entry (bisection, -/+GREAT: none)
        scalarField lower_;
        scalarField upper_;

        //- Reversals after which an entry is found by bisection (-1: never)
        label nFree_;

        //- Largest change asked for by a relaxed entry in the last call
        scalar residual_;

        //- Lower limit of the relaxation factor
        static const scalar minFactor_;

        //- Width of the bounds below which they count as closed
        static const scalar minWidth_;

public:

    // Constructors

        //- Construct empty (sized on the first call of relax); nFree: see
        //  the class description
        oscillationRelaxation(const label nFree = -1);

    // Member Functions

        //- Use every entry as it is again (call at the start of a time step)
        void reset();

        //- Values to use for the new values asked for
        tmp<scalarField> relax(const scalarField& newValues);

        //- Largest change asked for by a relaxed entry in the last call
        scalar residual() const
        {
            return residual_;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
