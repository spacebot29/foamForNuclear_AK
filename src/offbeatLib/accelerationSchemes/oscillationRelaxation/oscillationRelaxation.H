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
    Relaxation of a list of scalars that are updated once per iteration of
    a fixed-point loop (e.g. one value per slice). An entry is used as it is
    unless the change asked for reverses sign from one call to the next;
    from then on until reset() it is relaxed with the Aitken factor computed
    from its last two changes (omega = -omega_prev*r_prev/(r - r_prev),
    limited to 0.05-1). This damps a value that jumps back and forth between
    iterations without slowing down entries that converge monotonically.
    Optionally (nFree >= 0) an entry that has reversed more than nFree times
    since reset() is found by bisection instead: each call the direction of
    the change asked for gives a bound (a value asked to increase is a lower
    bound, one asked to decrease an upper bound) and the entry takes the
    middle of its bounds. An entry asked to jump between two fixed values
    (e.g. a state 0/1) then settles at the value where the asked direction
    reverses instead of cycling. When the bounds close (narrower than
    minWidth_) while a change is still asked for, the value has moved out of
    them: the bound on that side is dropped and the asked value used.
    residual() gives the largest change still asked for by a relaxed entry,
    for the convergence check of the caller. Not run-time selectable; the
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
