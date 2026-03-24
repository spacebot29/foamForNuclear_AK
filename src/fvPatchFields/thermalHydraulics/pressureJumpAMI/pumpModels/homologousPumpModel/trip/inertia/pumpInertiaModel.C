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

\*---------------------------------------------------------------------------*/

#include "pumpInertiaModel.H"
#include "InterpolateTableGF.H"
#include "Tuple2.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::pumpInertiaModel::parseTable
(
    const dictionary& dict,
    const word& keyword,
    scalarField& xVals,
    scalarField& yVals
)
{
    const List<Tuple2<scalar,scalar>> raw
    (
        dict.get<List<Tuple2<scalar,scalar>>>(keyword)
    );
    xVals.setSize(raw.size());
    yVals.setSize(raw.size());
    forAll(raw, i)
    {
        xVals[i] = raw[i].first();
        yVals[i] = raw[i].second();
    }
}


Foam::scalar Foam::pumpInertiaModel::interpolateCurve
(
    const scalarField& xVals,
    const scalarField& yVals,
    scalar x
)
{
    InterpolateTableGF<scalarField, scalar, scalar> table
    (
        xVals,
        yVals,
        InterpolateTableBaseGF::LINEAR,
        InterpolateTableBaseGF::FIXED
    );
    return table(x);
}


Foam::scalar Foam::pumpInertiaModel::evaluateBeta
(
    scalar q_norm,
    scalar omega_norm
) const
{
    if (mag(omega_norm) < SMALL && mag(q_norm) < SMALL) return 0;

    if (mag(omega_norm) > SMALL)
    {
        if (mag(q_norm / omega_norm) <= 1.0)
        {
            const label seg = (omega_norm > 0) ? 0 : 3;
            return interpolateCurve
            (
                torqueX_[seg], torqueY_[seg],
                q_norm / omega_norm
            ) * sqr(omega_norm);
        }
    }

    if (mag(q_norm) > SMALL)
    {
        const label seg = (q_norm > 0) ? 1 : 2;
        return interpolateCurve
        (
            torqueX_[seg], torqueY_[seg],
            omega_norm / q_norm
        ) * sqr(q_norm);
    }

    return 0;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::pumpInertiaModel::pumpInertiaModel
(
    const dictionary& inertiaDict,
    scalar omegaR,
    scalar QR
)
:
    I_(inertiaDict.get<scalar>("inertia")),
    TR_(inertiaDict.get<scalar>("TR")),
    rhoR_(inertiaDict.get<scalar>("rhoR")),
    omegaR_(omegaR),
    QR_(QR),
    frictionCoeffs_(inertiaDict.get<scalarList>("frictionCoeffs")),
    lastTimeIndex_(-1)
{
    if (frictionCoeffs_.size() != 4)
    {
        FatalErrorInFunction
            << "frictionCoeffs must have exactly 4 entries (C0 C1 C2 C3), "
            << "but " << frictionCoeffs_.size() << " were supplied."
            << exit(FatalError);
    }

    const wordList segNames
    {
        "seg1Torque", "seg2Torque", "seg3Torque", "seg4Torque"
    };
    forAll(segNames, s)
    {
        parseTable(inertiaDict, segNames[s], torqueX_[s], torqueY_[s]);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::pumpInertiaModel::integrate
(
    scalar dt,
    scalar& omega,
    scalar q_norm,
    scalar rhoMean,
    label timeIndex
)
{
    // Integrate only once per time step
    if (timeIndex == lastTimeIndex_) return;
    lastTimeIndex_ = timeIndex;

    const scalar omega_norm = omega / omegaR_;

    // Hydraulic torque [N·m] (TRACE Eq. 10-20)
    const scalar T_hy = evaluateBeta(q_norm, omega_norm) * TR_ * (rhoMean / rhoR_);

    // Friction torque [N·m] (TRACE Eq. 10-21)
    const scalar signOmega = (omega >= 0) ? 1.0 : -1.0;
    const scalar T_f =
        signOmega * frictionCoeffs_[0]
      + frictionCoeffs_[1] * (omega / omegaR_)
      + frictionCoeffs_[2] * (omega * mag(omega) / sqr(omegaR_))
      + frictionCoeffs_[3] * (pow3(omega) / pow3(omegaR_));

    // Explicit Euler update (TRACE Eq. 10-23)
    omega -= (dt / I_) * (T_hy + T_f);
}


void Foam::pumpInertiaModel::write(Ostream& os) const
{
    os.beginBlock("inertia");

    os.writeEntry("inertia", I_);
    os.writeEntry("TR",      TR_);
    os.writeEntry("rhoR",    rhoR_);

    const wordList segNames
    {
        "seg1Torque", "seg2Torque", "seg3Torque", "seg4Torque"
    };
    forAll(segNames, s)
    {
        List<Tuple2<scalar,scalar>> raw(torqueX_[s].size());
        forAll(raw, i)
        {
            raw[i] = Tuple2<scalar,scalar>(torqueX_[s][i], torqueY_[s][i]);
        }
        os.writeEntry(segNames[s], raw);
    }

    os.writeEntry("frictionCoeffs", frictionCoeffs_);
    os.endBlock();
}

// ************************************************************************* //
