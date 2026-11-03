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

#include "radialWall.H"
#include "tritiumArrhenius.H"
#include "mathematicalConstants.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(radialWall, 0);
    addToRunTimeSelectionTable(subScaleStructure, radialWall, dictionary);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::radialWall::trapped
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

Foam::radialWall::radialWall
(
    const word& name,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    pipeWall(name, dict, mesh),
    nW_(dict.get<label>("nCells")),
    trapN_(),
    trapK0_(),
    trapEk_(),
    trapP0_(),
    trapEp_(),
    rFace_(),
    Vw_(),
    lnRatio_(),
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
    ca_(cells_.size(), scalarList(max(nW_, 1), Zero)),
    cb_(cells_.size(), scalarList(max(nW_, 1), Zero)),
    gamma_(cells_.size(), Zero),
    delta_(cells_.size(), Zero),
    Tlast_(cells_.size(), Zero),
    rDeltaT_(0),
    lambda_(0),
    timeIndex_(-1),
    change_(0)
{
    if (nW_ < 1)
    {
        FatalIOErrorInFunction(dict)
            << "Sub-scale structure " << name_ << ": nCells must be at "
            << "least 1" << exit(FatalIOError);
    }

    // Traps of the wall material, one sub-dictionary per trap type
    const dictionary& trapsDict =
        dict.subDict("material").subOrEmptyDict("traps");

    DynamicList<scalar> n, k0, Ek, p0, Ep;
    for (const entry& e : trapsDict)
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

    // Uniform radial cells across the wall, per unit length of a tube
    const scalar pi = constant::mathematical::pi;
    const scalar ri = rIn();
    const scalar ro = ri + thickness_;
    const scalar dr = thickness_/nW_;

    rFace_.setSize(nW_ + 1);
    forAll(rFace_, facei)
    {
        rFace_[facei] = ri + facei*dr;
    }
    rFace_.last() = ro;

    Vw_.setSize(nW_);
    scalarList rCentre(nW_);
    forAll(Vw_, j)
    {
        Vw_[j] = pi*(sqr(rFace_[j + 1]) - sqr(rFace_[j]));
        rCentre[j] = 0.5*(rFace_[j] + rFace_[j + 1]);
    }

    lnRatio_.setSize(nW_ + 1);
    lnRatio_[0] = log(rCentre[0]/ri);
    for (label j = 1; j < nW_; ++j)
    {
        lnRatio_[j] = log(rCentre[j]/rCentre[j - 1]);
    }
    lnRatio_[nW_] = log(ro/rCentre[nW_ - 1]);

    // State: read on restart, an empty wall otherwise
    const label nState = nW_*(1 + nTraps());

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
            << ", the wall starts empty" << nl
            << "    The state of the wall is not decomposed or"
            << " reconstructed; restart with the same decomposition" << endl;
    }

    if (state_.size() != cells_.size())
    {
        FatalIOErrorInFunction(dict)
            << "Sub-scale structure " << name_ << ": " << state_.objectPath()
            << " holds " << state_.size() << " cells, the zone "
            << cells_.size() << nl
            << "    The state of the wall is not decomposed or "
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
                << " values per cell, the wall " << nState << " (nCells "
                << nW_ << ", " << nTraps() << " traps)" << nl
                << "    Delete the file to restart with an empty wall"
                << exit(FatalIOError);
        }
    }

    state0_ = state_;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::radialWall::linearise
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

    const scalar twoPi = constant::mathematical::twoPi;
    const scalar ri = rIn();
    const scalar ro = ri + thickness_;
    const scalar Am = mediumArea();

    // Tridiagonal system of one tube, with two right-hand sides: the
    // sources of the wall (a) and a unit concentration of the medium (b)
    scalarList lower(nW_, Zero), diag(nW_), upper(nW_, Zero);
    scalarList ra(nW_), rb(nW_);

    forAll(cells_, i)
    {
        const label celli = cells_[i];
        const scalar Ti = T[celli];
        Tlast_[i] = Ti;

        const scalarList& s = state_[i];
        const scalarList& s0 = state0_[i];

        const scalar Dwi = Dw(Ti);
        const scalar Kwi = Kw(Ti);
        const scalar K = Kmedium_.K(Ti);

        // Storage, decay and trapping in every radial cell
        forAll(diag, j)
        {
            diag[j] = Vw_[j]*(rDeltaT + lambda);
            ra[j] = Vw_[j]*rDeltaT*s0[j];
            rb[j] = 0;

            for (label t = 0; t < nTraps(); ++t)
            {
                const label k = (1 + t)*nW_ + j;

                scalar b;
                const scalar Ct = trapped(t, Ti, s0[k], s[j], b);
                const scalar a = Ct - b*s[j];

                diag[j] += Vw_[j]*(rDeltaT + lambda)*b;
                ra[j] += Vw_[j]*(rDeltaT*s0[k] - (rDeltaT + lambda)*a);
            }
        }

        // Diffusion between the radial cells
        for (label j = 1; j < nW_; ++j)
        {
            const scalar G = twoPi*Dwi/lnRatio_[j];
            diag[j - 1] += G;
            diag[j] += G;
            upper[j - 1] = -G;
            lower[j] = -G;
        }

        // Inner surface. The medium brings h (C - C_s) per unit length, with
        // h = 2 pi ri k and C_s = (K/Kw) c_s in equilibrium with the wall
        // surface c_s; the first half cell carries Gi (c_s - c_0). Without
        // c_s: flux in = A C - B c_0
        const scalar h =
            twoPi*ri*massTransfer(Ti, magU[celli]/alpha_[i], D[celli]);
        const scalar e = h*K/Kwi;
        const scalar Gi = twoPi*Dwi/lnRatio_[0];
        const scalar A = (h > 0) ? Gi*h/(Gi + e) : 0;
        const scalar B = (h > 0) ? Gi*e/(Gi + e) : 0;

        diag[0] += B;
        rb[0] = A;

        // Outer surface: flux out = Go (c_last - c_o), linearised around
        // the last profile as gamma c_last - delta
        const scalar Go = twoPi*Dwi/lnRatio_[nW_];
        const scalar cLast = max(s[nW_ - 1], scalar(0));

        if (outside_ == outsideType::sieverts)
        {
            gamma_[i] = Go;
            delta_[i] = Go*Kwi*sqrt(pOut());
        }
        else
        {
            // Go (c_last - c_o) = a (c_o^2 - Kw^2 p), a = 2 pi ro Kr: a
            // quadratic in c_o, solved free of cancellation
            const scalar a = twoPi*ro*Kr(Ti);
            const scalar src = Go*cLast + a*sqr(Kwi)*pOut();
            const scalar co = 2*src/(Go + sqrt(sqr(Go) + 4*a*src));
            const scalar F = Go*(cLast - co);

            if (co <= 0 && a > 0)
            {
                // An empty wall facing vacuum has no slope (the flux grows
                // as co^2), and a steady state started from zero would be
                // singular: perfect sink for this iteration, the next ones
                // linearise the recombination
                gamma_[i] = Go;
                delta_[i] = 0;
            }
            else
            {
                gamma_[i] = Go*2*a*co/(2*a*co + Go);
                delta_[i] = gamma_[i]*cLast - F;
            }
        }

        diag[nW_ - 1] += gamma_[i];
        ra[nW_ - 1] += delta_[i];

        // Thomas algorithm, both right-hand sides at once
        for (label j = 1; j < nW_; ++j)
        {
            const scalar m = lower[j]/diag[j - 1];
            diag[j] -= m*upper[j - 1];
            ra[j] -= m*ra[j - 1];
            rb[j] -= m*rb[j - 1];
        }

        scalarList& ca = ca_[i];
        scalarList& cb = cb_[i];

        ca[nW_ - 1] = ra[nW_ - 1]/max(diag[nW_ - 1], VSMALL);
        cb[nW_ - 1] = rb[nW_ - 1]/max(diag[nW_ - 1], VSMALL);
        for (label j = nW_ - 2; j >= 0; --j)
        {
            ca[j] = (ra[j] - upper[j]*ca[j + 1])/max(diag[j], VSMALL);
            cb[j] = (rb[j] - upper[j]*cb[j + 1])/max(diag[j], VSMALL);
        }

        // Uptake per unit volume of the cell (the medium fills the
        // fraction alpha), exactly linear in C
        q0_[i] = alpha_[i]*(-B*ca[0]/Am);
        q1_[i] = alpha_[i]*((A - B*cb[0])/Am);
    }
}


void Foam::radialWall::update(const scalarField& C)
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

        for (label j = 0; j < nW_; ++j)
        {
            const scalar cOld = s[j];
            const scalar c = ca[j] + Ci*cb[j];

            // Traps from the same linearisation as the system just solved,
            // so the wall balance closes at every iteration
            for (label t = 0; t < nTraps(); ++t)
            {
                const label k = (1 + t)*nW_ + j;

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


Foam::scalar Foam::radialWall::inventory() const
{
    const scalarField& V = mesh_.V();
    const scalar Am = mediumArea();

    scalar total = 0;
    forAll(cells_, i)
    {
        const scalarList& s = state_[i];

        // Atoms per unit length of a tube, times the length of tube in the
        // cell
        scalar perLength = 0;
        for (label j = 0; j < nW_; ++j)
        {
            scalar cTotal = s[j];
            for (label t = 0; t < nTraps(); ++t)
            {
                cTotal += s[(1 + t)*nW_ + j];
            }
            perLength += Vw_[j]*cTotal;
        }

        // Length of tube in the cell: alpha V/Am
        total += alpha_[i]*(perLength*V[cells_[i]]/Am);
    }

    return returnReduce(total, sumOp<scalar>());
}


Foam::scalar Foam::radialWall::release() const
{
    const scalarField& V = mesh_.V();
    const scalar Am = mediumArea();

    scalar total = 0;
    forAll(cells_, i)
    {
        const scalar perLength =
            gamma_[i]*state_[i][nW_ - 1] - delta_[i];

        total += alpha_[i]*(perLength*V[cells_[i]]/Am);
    }

    return returnReduce(total, sumOp<scalar>());
}


// ************************************************************************* //
