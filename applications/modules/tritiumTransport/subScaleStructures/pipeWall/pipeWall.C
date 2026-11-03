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

#include "pipeWall.H"
#include "tritiumArrhenius.H"
#include "Constant.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(pipeWall, 0);
}


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

Foam::scalar Foam::pipeWall::massTransfer
(
    const scalar T,
    const scalar magU,
    const scalar D
) const
{
    const scalar nu = nu_->value(T);
    const scalar Re = magU*Dh_/nu;
    const scalar Sc = nu/max(D, VSMALL);

    const scalar Sh = shA_ + shB_*pow(Re, shM_)*pow(Sc, shN_);

    return Sh*D/Dh_;
}


Foam::scalar Foam::pipeWall::Dw(const scalar T) const
{
    return tritium::arrhenius(Dw0_, EDw_, T);
}


Foam::scalar Foam::pipeWall::Kw(const scalar T) const
{
    return tritium::arrhenius(Kw0_, EKw_, T);
}


Foam::scalar Foam::pipeWall::Kr(const scalar T) const
{
    return tritium::arrhenius(Kr0_, Er_, T);
}


Foam::scalar Foam::pipeWall::pOut() const
{
    return max(pOut_->value(mesh_.time().timeOutputValue()), scalar(0));
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::pipeWall::pipeWall
(
    const word& name,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    subScaleStructure(name, dict, mesh),
    Dh_(dict.get<scalar>("Dh")),
    thickness_(dict.get<scalar>("thickness")),
    volumeFraction_(dict.getOrDefault<scalar>("volumeFraction", 0)),
    shA_(0),
    shB_(0),
    shM_(0),
    shN_(0),
    nu_(Function1<scalar>::New("nu", dict, &mesh)),
    Kmedium_(mesh.thisDb()),
    Dw0_(0),
    EDw_(0),
    Kw0_(0),
    EKw_(0),
    outside_(outsideType::sieverts),
    pOut_(nullptr),
    Kr0_(0),
    Er_(0)
{
    if (Dh_ <= 0 || thickness_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "Sub-scale structure " << name_ << ": Dh and thickness must "
            << "be positive" << exit(FatalIOError);
    }

    if (volumeFraction_ < 0 || volumeFraction_ >= 1)
    {
        FatalIOErrorInFunction(dict)
            << "Sub-scale structure " << name_ << ": volumeFraction "
            << volumeFraction_ << " must be within [0, 1)"
            << exit(FatalIOError);
    }

    // The wall and the medium are in equilibrium with the same pressure:
    // both follow Sieverts' law
    if (Kmedium_.exponent() != 0.5)
    {
        FatalIOErrorInFunction(dict)
            << "Sub-scale structure " << name_ << ": the medium of region "
            << mesh.name() << " follows Henry's law; the wall models need "
            << "Sieverts' law in the medium" << exit(FatalIOError);
    }

    const dictionary& mt = dict.subDict("massTransfer");
    shA_ = mt.getOrDefault<scalar>("a", 0);
    shB_ = mt.getOrDefault<scalar>("b", 0);
    shM_ = mt.getOrDefault<scalar>("m", 0);
    shN_ = mt.getOrDefault<scalar>("n", 0);

    const dictionary& mat = dict.subDict("material");
    Dw0_ = mat.get<scalar>("D0");
    EDw_ = mat.get<scalar>("ED");
    Kw0_ = mat.get<scalar>("KS0");
    EKw_ = mat.get<scalar>("ES");

    const dictionary& out = dict.subDict("outside");
    const word type(out.get<word>("type"));
    pOut_ = Function1<scalar>::NewIfPresent("pressure", out, &mesh);
    if (!pOut_)
    {
        pOut_.reset(new Function1Types::Constant<scalar>("pressure", 0));
    }

    if (type == "recombination")
    {
        outside_ = outsideType::recombination;
        Kr0_ = out.get<scalar>("Kr0");
        Er_ = out.getOrDefault<scalar>("Er", 0);
    }
    else if (type != "sieverts")
    {
        FatalIOErrorInFunction(out)
            << "Sub-scale structure " << name_ << ": outside type " << type
            << " unknown; use sieverts or recombination"
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::pipeWall::addVolumeFraction(scalarField& fraction) const
{
    forAll(cells_, i)
    {
        fraction[cells_[i]] += volumeFraction_;
    }
}


// ************************************************************************* //
