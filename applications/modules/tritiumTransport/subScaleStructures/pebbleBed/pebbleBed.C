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

\*---------------------------------------------------------------------------*/

#include "pebbleBed.H"
#include "tritiumArrhenius.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(pebbleBed, 0);
    addToRunTimeSelectionTable(subScaleStructure, pebbleBed, dictionary);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::pebbleBed::massTransfer
(
    const scalar T,
    const scalar magU,
    const scalar D
) const
{
    const scalar nu = nu_->value(T);
    const scalar Re = magU*d_/nu;
    const scalar Sc = nu/max(D, VSMALL);

    const scalar Sh = shA_ + shB_*pow(Re, shM_)*pow(Sc, shN_);

    return Sh*D/d_;
}


Foam::scalar Foam::pebbleBed::trapped
(
    const label t,
    const scalar T,
    const scalar Ct0,
    const scalar c,
    scalar& dCtdc
) const
{
    // Implicit Euler, as for the traps of the region:
    //   (Ct - Ct0) rDeltaT = k c (n - Ct) - (p + lambda) Ct
    // gives Ct(c) = (rDeltaT Ct0 + k n c)/(rDeltaT + k c + p + lambda)
    const scalar n = trapN_[t];
    const scalar k = tritium::arrhenius(trapK0_[t], trapEk_[t], T);
    const scalar p = tritium::arrhenius(trapP0_[t], trapEp_[t], T);
    const scalar cc = max(c, scalar(0));
    const scalar den = max(rDeltaT_ + k*cc + p + lambda_, VSMALL);

    dCtdc =
        max
        (
            k*(rDeltaT_*(n - Ct0) + n*(p + lambda_))/sqr(den),
            scalar(0)
        );

    return (rDeltaT_*Ct0 + k*n*cc)/den;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::pebbleBed::pebbleBed
(
    const word& name,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    subScaleStructure(name, dict, mesh),
    d_(dict.get<scalar>("diameter")),
    phi_(dict.get<scalar>("volumeFraction")),
    nP_(dict.get<label>("nCells")),
    shA_(0),
    shB_(0),
    shM_(0),
    shN_(0),
    nu_(Function1<scalar>::New("nu", dict, &mesh)),
    Kmedium_(mesh.thisDb()),
    Dp0_(0),
    EDp_(0),
    Kpebble_(nullptr),
    trapN_(),
    trapK0_(),
    trapEk_(),
    trapP0_(),
    trapEp_(),
    source_
    (
        IOobject
        (
            IOobject::groupName("tritiumSource", name),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless/dimVolume/dimTime, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    rFace_(),
    Vp_(),
    rInvDiff_(),
    state_
    (
        IOobject
        (
            "subScale_" + name,
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        cells_.size()
    ),
    state0_(),
    ca_(cells_.size(), scalarList(max(nP_, 1), Zero)),
    cb_(cells_.size(), scalarList(max(nP_, 1), Zero)),
    Tlast_(cells_.size(), Zero),
    rDeltaT_(0),
    lambda_(0),
    timeIndex_(-1),
    change_(0)
{
    if (d_ <= 0 || phi_ <= 0 || phi_ >= 1 || nP_ < 1)
    {
        FatalIOErrorInFunction(dict)
            << "Sub-scale structure " << name_ << ": diameter must be "
            << "positive, volumeFraction between 0 and 1 and nCells at "
            << "least 1" << exit(FatalIOError);
    }

    const dictionary& mt = dict.subDict("massTransfer");
    shA_ = mt.getOrDefault<scalar>("a", 0);
    shB_ = mt.getOrDefault<scalar>("b", 0);
    shM_ = mt.getOrDefault<scalar>("m", 0);
    shN_ = mt.getOrDefault<scalar>("n", 0);

    // Pebble material: diffusivity, solubility (either law) and traps,
    // one sub-dictionary per trap type
    const dictionary& mat = dict.subDict("material");
    Dp0_ = mat.get<scalar>("D0");
    EDp_ = mat.get<scalar>("ED");
    Kpebble_.reset(new tritiumSolubility(mat));

    DynamicList<scalar> n, k0, Ek, p0, Ep;
    for (const entry& e : mat.subOrEmptyDict("traps"))
    {
        if (e.isDict())
        {
            const dictionary& td = e.dict();
            n.append(td.get<scalar>("density"));
            k0.append(td.get<scalar>("k0"));
            Ek.append(td.get<scalar>("Ek"));
            p0.append(td.get<scalar>("p0"));
            Ep.append(td.get<scalar>("Ep"));
        }
    }
    trapN_.transfer(n);
    trapK0_.transfer(k0);
    trapEk_.transfer(Ek);
    trapP0_.transfer(p0);
    trapEp_.transfer(Ep);

    // Uniform radial cells from the centre to the surface of a pebble
    const scalar pi = constant::mathematical::pi;
    const scalar R = 0.5*d_;
    const scalar dr = R/nP_;

    rFace_.setSize(nP_ + 1);
    forAll(rFace_, facei)
    {
        rFace_[facei] = facei*dr;
    }
    rFace_.last() = R;

    Vp_.setSize(nP_);
    scalarList rCentre(nP_);
    forAll(Vp_, j)
    {
        Vp_[j] = 4*pi/3*(pow3(rFace_[j + 1]) - pow3(rFace_[j]));
        rCentre[j] = 0.5*(rFace_[j] + rFace_[j + 1]);
    }

    // No flux through the centre: rInvDiff_[0] is not used
    rInvDiff_.setSize(nP_ + 1, Zero);
    for (label j = 1; j < nP_; ++j)
    {
        rInvDiff_[j] = 1/rCentre[j - 1] - 1/rCentre[j];
    }
    rInvDiff_[nP_] = 1/rCentre[nP_ - 1] - 1/R;

    // State: read on restart, empty pebbles otherwise
    const label nState = nP_*(1 + nTraps());

    if
    (
        mesh_.time().value() > 0
     && !IOobject(state_.name(), mesh_.time().timeName(), mesh_)
            .typeHeaderOk<scalarListIOList>(true)
    )
    {
        WarningInFunction
            << "Sub-scale structure " << name_ << ": no " << state_.name()
            << " at time " << mesh_.time().timeName()
            << ", the pebbles start empty" << nl
            << "    The state of the pebbles is not decomposed or"
            << " reconstructed; restart with the same decomposition" << endl;
    }

    if (state_.size() != cells_.size())
    {
        FatalIOErrorInFunction(dict)
            << "Sub-scale structure " << name_ << ": " << state_.objectPath()
            << " holds " << state_.size() << " cells, the zone "
            << cells_.size() << nl
            << "    The state of the pebbles is not decomposed or "
            << "reconstructed; restart with the same decomposition"
            << exit(FatalIOError);
    }

    forAll(state_, i)
    {
        if (state_[i].empty())
        {
            state_[i].setSize(nState, Zero);
        }
        else if (state_[i].size() != nState)
        {
            FatalIOErrorInFunction(dict)
                << "Sub-scale structure " << name_ << ": "
                << state_.objectPath() << " holds " << state_[i].size()
                << " values per cell, the pebbles " << nState << " (nCells "
                << nP_ << ", " << nTraps() << " traps)" << nl
                << "    Delete the file to restart with empty pebbles"
                << exit(FatalIOError);
        }
    }

    state0_ = state_;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::pebbleBed::linearise
(
    const scalarField& C,
    const scalarField& T,
    const scalarField& magU,
    const scalarField& D,
    const scalar rDeltaT,
    const scalar lambda
)
{
    // New time step: the state reached is the start of the next one
    const label timeIndex = mesh_.time().timeIndex();
    if (timeIndex_ != timeIndex)
    {
        timeIndex_ = timeIndex;
        state0_ = state_;
    }

    rDeltaT_ = rDeltaT;
    lambda_ = lambda;

    const scalar fourPi = 4*constant::mathematical::pi;
    const scalar R = 0.5*d_;
    const scalar Np = pebbleDensity();
    const bool sameLaw = (Kpebble_->exponent() == Kmedium_.exponent());

    // Tridiagonal system of one pebble
    scalarList lower(nP_, Zero), diag(nP_), upper(nP_, Zero);
    scalarList ra(nP_), rb(nP_);

    forAll(cells_, i)
    {
        const label celli = cells_[i];
        const scalar Ti = T[celli];
        Tlast_[i] = Ti;

        const scalarList& s = state_[i];
        const scalarList& s0 = state0_[i];

        const scalar Dpi = tritium::arrhenius(Dp0_, EDp_, Ti);
        const scalar Si = source_[celli];

        // Storage, decay, trapping and source in every radial cell
        forAll(diag, j)
        {
            diag[j] = Vp_[j]*(rDeltaT + lambda);
            ra[j] = Vp_[j]*(rDeltaT*s0[j] + Si);
            rb[j] = 0;

            for (label t = 0; t < nTraps(); ++t)
            {
                const label k = (1 + t)*nP_ + j;

                scalar b;
                const scalar Ct = trapped(t, Ti, s0[k], s[j], b);
                const scalar a = Ct - b*s[j];

                diag[j] += Vp_[j]*(rDeltaT + lambda)*b;
                ra[j] += Vp_[j]*(rDeltaT*s0[k] - (rDeltaT + lambda)*a);
            }
        }

        // Diffusion between the radial cells
        for (label j = 1; j < nP_; ++j)
        {
            const scalar G = fourPi*Dpi/rInvDiff_[j];
            diag[j - 1] += G;
            diag[j] += G;
            upper[j - 1] = -G;
            lower[j] = -G;
        }

        // Surface
        const scalar Go = fourPi*Dpi/rInvDiff_[nP_];
        const scalar h =
            fourPi*sqr(R)*massTransfer(Ti, magU[celli], D[celli]);
        const scalar Kp = Kpebble_->K(Ti);
        const scalar Km = Kmedium_.K(Ti);

        scalar A = 0, B = 0, F0 = 0;

        if (h > 0 && sameLaw)
        {
            // C_s = (Km/Kp) c_s
            const scalar e = h*Km/Kp;
            A = Go*h/(Go + e);
            B = Go*e/(Go + e);
        }
        else if (h > 0)
        {
            // Sieverts on one side, Henry on the other
            const scalar cLast = s[nP_ - 1];
            scalar slope;
            const scalar cs =
                tritiumSolubility::mixedFace
                (
                    Go, Kp, Kpebble_->exponent(),
                    h, Km,
                    cLast, C[celli],
                    slope
                );

            A = slope*h;
            B = Go*(1 - slope);
            F0 = Go*(slope*cLast - cs) + slope*h*C[celli];
        }

        diag[nP_ - 1] += B;
        ra[nP_ - 1] -= F0;
        rb[nP_ - 1] = A;

        for (label j = 1; j < nP_; ++j)
        {
            const scalar m = lower[j]/diag[j - 1];
            diag[j] -= m*upper[j - 1];
            ra[j] -= m*ra[j - 1];
            rb[j] -= m*rb[j - 1];
        }

        scalarList& ca = ca_[i];
        scalarList& cb = cb_[i];

        ca[nP_ - 1] = ra[nP_ - 1]/max(diag[nP_ - 1], VSMALL);
        cb[nP_ - 1] = rb[nP_ - 1]/max(diag[nP_ - 1], VSMALL);
        for (label j = nP_ - 2; j >= 0; --j)
        {
            ca[j] = (ra[j] - upper[j]*ca[j + 1])/max(diag[j], VSMALL);
            cb[j] = (rb[j] - upper[j]*cb[j + 1])/max(diag[j], VSMALL);
        }

        // Uptake per unit volume of the bed, -Np F, exactly linear in C
        q0_[i] = -Np*(B*ca[nP_ - 1] + F0);
        q1_[i] = Np*(A - B*cb[nP_ - 1]);
    }
}


void Foam::pebbleBed::update(const scalarField& C)
{
    scalar dcMax = 0;
    scalar cMax = 0;

    forAll(cells_, i)
    {
        const scalar Ci = C[cells_[i]];
        const scalarList& ca = ca_[i];
        const scalarList& cb = cb_[i];
        const scalarList& s0 = state0_[i];
        scalarList& s = state_[i];

        for (label j = 0; j < nP_; ++j)
        {
            const scalar cOld = s[j];
            const scalar c = ca[j] + Ci*cb[j];

            // Traps from the same linearisation as the system just solved
            for (label t = 0; t < nTraps(); ++t)
            {
                const label k = (1 + t)*nP_ + j;

                scalar b;
                const scalar Ct = trapped(t, Tlast_[i], s0[k], cOld, b);
                s[k] = Ct + b*(c - cOld);
            }

            s[j] = c;
            dcMax = max(dcMax, mag(c - cOld));
            cMax = max(cMax, mag(c));
        }

        q_[i] = q0_[i] + q1_[i]*Ci;
    }

    change_ =
        returnReduce(dcMax, maxOp<scalar>())
       /max(returnReduce(cMax, maxOp<scalar>()), VSMALL);
}


void Foam::pebbleBed::addVolumeFraction(scalarField& fraction) const
{
    forAll(cells_, i)
    {
        fraction[cells_[i]] += phi_;
    }
}


Foam::scalar Foam::pebbleBed::inventory() const
{
    const scalarField& V = mesh_.V();
    const scalar Np = pebbleDensity();

    scalar total = 0;
    forAll(cells_, i)
    {
        const scalarList& s = state_[i];

        // Atoms in a pebble, times the pebbles in the cell
        scalar perPebble = 0;
        for (label j = 0; j < nP_; ++j)
        {
            scalar cTotal = s[j];
            for (label t = 0; t < nTraps(); ++t)
            {
                cTotal += s[(1 + t)*nP_ + j];
            }
            perPebble += Vp_[j]*cTotal;
        }

        total += perPebble*Np*V[cells_[i]];
    }

    return returnReduce(total, sumOp<scalar>());
}


// ************************************************************************* //
