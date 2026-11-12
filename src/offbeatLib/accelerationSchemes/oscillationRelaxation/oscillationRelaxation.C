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

\*---------------------------------------------------------------------------*/

#include "oscillationRelaxation.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

const Foam::scalar Foam::oscillationRelaxation::minFactor_ = 0.05;

const Foam::scalar Foam::oscillationRelaxation::minWidth_ = 1e-4;

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::oscillationRelaxation::oscillationRelaxation(const label nFree)
:
    used_(),
    change_(),
    factor_(),
    nReversals_(),
    lower_(),
    upper_(),
    nFree_(nFree),
    residual_(0)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::oscillationRelaxation::reset()
{
    change_ = 0.0;
    factor_ = 1.0;
    nReversals_ = 0;
    lower_ = -GREAT;
    upper_ = GREAT;
    residual_ = 0;
}


Foam::tmp<Foam::scalarField> Foam::oscillationRelaxation::relax
(
    const scalarField& newValues
)
{
    // First call (or new size): nothing to relax against
    if (used_.size() != newValues.size())
    {
        used_ = newValues;
        change_.setSize(newValues.size(), 0.0);
        factor_.setSize(newValues.size(), 1.0);
        nReversals_.setSize(newValues.size(), 0);
        lower_.setSize(newValues.size(), -GREAT);
        upper_.setSize(newValues.size(), GREAT);
        residual_ = 0;

        return tmp<scalarField>(new scalarField(newValues));
    }

    tmp<scalarField> tvalues(new scalarField(newValues));
    scalarField& values = tvalues.ref();

    residual_ = 0;

    forAll(values, i)
    {
        const scalar change = newValues[i] - used_[i];
        const scalar changePrev = change_[i];

        const bool reversed = change*changePrev < 0;

        if (reversed)
        {
            nReversals_[i]++;
        }

        // Bounds from the direction of the change asked for
        if (nFree_ >= 0)
        {
            if (change > 0)
            {
                lower_[i] = used_[i];
            }
            else if (change < 0)
            {
                upper_[i] = used_[i];
            }
        }

        if (nFree_ >= 0 && nReversals_[i] > nFree_)
        {
            change_[i] = change;

            if (change == 0)
            {
                continue;
            }

            residual_ = max(residual_, mag(change));

            const bool bounded =
                upper_[i] < GREAT && lower_[i] > -GREAT
             && upper_[i] - lower_[i] > minWidth_;

            if (bounded)
            {
                // Bisection: the middle of the bounds
                values[i] = 0.5*(lower_[i] + upper_[i]);
            }
            else
            {
                // Bounds closed or open on one side: the asked value, with the
                // bound on its side dropped
                if (change > 0)
                {
                    upper_[i] = GREAT;
                }
                else
                {
                    lower_[i] = -GREAT;
                }
            }

            continue;
        }
        else if
        (
            (reversed || factor_[i] < 1)
         && mag(change - changePrev) > SMALL
        )
        {
            // Aitken factor once the change has reversed sign
            factor_[i] =
                min(max(-factor_[i]*changePrev/(change - changePrev), minFactor_), 1.0);
        }

        if (factor_[i] < 1)
        {
            values[i] = used_[i] + factor_[i]*change;
            residual_ = max(residual_, mag(change));
        }

        change_[i] = change;
    }

    used_ = values;

    return tvalues;
}

// ************************************************************************* //
