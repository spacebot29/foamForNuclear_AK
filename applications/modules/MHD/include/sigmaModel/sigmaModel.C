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

#include "sigmaModel.H"
#include "Polynomial.H" 

static const Foam::dimensionSet dimSigma(-1, -3, 3, 0, 0, 2, 0);  // [S/m]


Foam::sigmaModel::sigmaModel(const fvMesh& mesh)
:
    IOdictionary
    (
        IOobject
        (
            "sigmaProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ_IF_MODIFIED,
            IOobject::NO_WRITE
        )
    ),
    sigma_
    (
        IOobject
        (
            "sigma",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("sigma", dimSigma, 1.0)
    ),
    sigmaCoeffs_()
{
    readCoeffs();
}

void Foam::sigmaModel::readCoeffs()
{
    sigmaCoeffs_ = get<scalarList>("sigmaCoeffs");

    if (sigmaCoeffs_.empty() || sigmaCoeffs_.size() > 8)
    {
        FatalIOErrorInFunction(*this)
            << "sigmaCoeffs has " << sigmaCoeffs_.size() << " coefficients:"
            << " give 1 to 8, a_0 ... a_7 of sigma(T) = sum_i a_i T^i [S/m]"
            << exit(FatalIOError);
    }

    // The missing coefficients are zero (Polynomial<8> needs all eight)
    const label n = sigmaCoeffs_.size();
    sigmaCoeffs_.resize(8);
    for (label i = n; i < 8; ++i)
    {
        sigmaCoeffs_[i] = 0;
    }
}

void Foam::sigmaModel::correct(const volScalarField& T)
{
    Polynomial<8> poly(sigmaCoeffs_);
    forAll(sigma_, celli)
    {
        sigma_[celli] = poly.value(T[celli]);
    }

    // Update boundary patches
    volScalarField::Boundary& sigmaBf = sigma_.boundaryFieldRef();
    forAll(sigmaBf, patchi)
    {
        fvPatchScalarField& sigmaPatch = sigmaBf[patchi];
        const fvPatchScalarField& TPatch = T.boundaryField()[patchi];

        forAll(sigmaPatch, facei)
        {
            sigmaPatch[facei] = poly.value(TPatch[facei]);
        }
    }
}

bool Foam::sigmaModel::read()
{
    if (IOdictionary::regIOobject::read())
    {
        readCoeffs();
        return true;
    }
    return false;
}

