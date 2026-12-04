/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.         |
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

    This particular snippet of code is developed according to the developer's
    knowledge and experience in OpenFOAM. The users should be aware that
    there is a chance of bugs in the code, though we've thoroughly test it.
    The source code may not be in the OpenFOAM coding style, and it might not
    be making use of inheritance of classes to full extent.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/


#include "nuclearDataOneEnergy.H"
#include "SquareMatrix.H"
#include "radialBasisFunctionInterpolation.H"


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::nuclearDataOneEnergy::nuclearDataOneEnergy
(
    const word zoneName,
    const label mode,
    const label nParameters
) :
    zoneName_(zoneName),
    polyharmonicSplineMode_(mode),
    nParameters_(nParameters),
    reducedParamIdx_(0),
    isParameterList_(nParameters_),
    data_(0),
    parameterList_(nParameters_),
    pointList_(0),
    weights_(0),
    currValueReduced_(0)
{

}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::nuclearDataOneEnergy::addData
(
    const scalar value,
    const List<scalar>& parameters
)
{
    data_.append(value);
    forAll(parameters, paramI)
    {
        parameterList_[paramI].append(parameters[paramI]);
    }
}


void Foam::nuclearDataOneEnergy::build()
{
    // Look for valid perturbed parameters
    reducedParamIdx_.clear();
    forAll(parameterList_, paramI)
    {
        isParameterList_[paramI] = !isAllSameValues(parameterList_[paramI]);
        if (isParameterList_[paramI])
        {
            reducedParamIdx_.append(paramI);
        }
    }

    currValueReduced_.resize(reducedParamIdx_.size());

    // Build interpolation scheme
    if (data_.size() >= 2 && reducedParamIdx_.size() >= 1)
    {
        // Create reduced data point space, otherwise RBF matrix is non
        // inversible
        pointList_.clear();
        forAll(isParameterList_, paramI)
        {
            if (isParameterList_[paramI])
            {
                pointList_.append(parameterList_[paramI]);
            }
        }

        // Compute radial basis function weights; the inverse of the RBF
        // matrix is needed for them only
        SquareMatrix<scalar> invRBFmatrix;
        weights_ =
            Foam::radialBasisFunctionInterpolation::solvePolyharmonicSpline
            (
                pointList_, data_, invRBFmatrix, polyharmonicSplineMode_
            );
    }
}

Foam::scalar Foam::nuclearDataOneEnergy::getRef() const
{
    return(data_.first());
}


bool Foam::nuclearDataOneEnergy::nonZero() const
{
    for (const scalar value : data_)
    {
        if (value != 0)
        {
            return true;
        }
    }

    return false;
}

Foam::scalar Foam::nuclearDataOneEnergy::get
(
    const List<scalar>& parameters,
    const bool isParametrize
)
{
    if (reducedParamIdx_.size() == 0 || !isParametrize)
    {
        return(data_.first());
    }

    // Build reduced parameter list
    forAll(reducedParamIdx_, paramI)
    {
        currValueReduced_[paramI] = parameters[reducedParamIdx_[paramI]];
    }

    return
    (
        Foam::radialBasisFunctionInterpolation::polyharmonicSpline
        (
            weights_, pointList_, currValueReduced_, polyharmonicSplineMode_
        )
    );
}


void Foam::nuclearDataOneEnergy::kernelValues
(
    const List<scalar>& parameters,
    scalarList& reducedValues,
    scalarList& kernel,
    boolList& apart
) const
{
    reducedValues.resize(reducedParamIdx_.size());
    forAll(reducedParamIdx_, paramI)
    {
        reducedValues[paramI] = parameters[reducedParamIdx_[paramI]];
    }

    if (reducedParamIdx_.empty())
    {
        kernel.clear();
        apart.clear();
        return;
    }

    // Distances and kernel as in polyharmonicSpline(), which skips the data
    // points at distance 0
    kernel.resize(pointList_.first().size());
    apart.resize(pointList_.first().size());

    forAll(kernel, dataI)
    {
        scalar rSquare(0.0);
        forAll(reducedValues, paramI)
        {
            rSquare += sqr(reducedValues[paramI] - pointList_[paramI][dataI]);
        }

        apart[dataI] = (rSquare > 0);
        kernel[dataI] =
            apart[dataI]
          ? Foam::radialBasisFunctionInterpolation::polyharmonicSplineFunction
            (
                rSquare,
                polyharmonicSplineMode_
            )
          : 0;
    }
}


Foam::scalar Foam::nuclearDataOneEnergy::get
(
    const scalarList& reducedValues,
    const scalarList& kernel,
    const boolList& apart,
    const bool isParametrize
) const
{
    if (reducedParamIdx_.size() == 0 || !isParametrize)
    {
        return(data_.first());
    }

    // Polynomial part, then the kernel terms, in the order of
    // polyharmonicSpline()
    const label nx(pointList_.first().size());

    scalar res(weights_[nx]);
    forAll(reducedValues, paramI)
    {
        res += weights_[nx+paramI+1] * reducedValues[paramI];
    }

    forAll(kernel, dataI)
    {
        if (apart[dataI])
        {
            res += weights_[dataI] * kernel[dataI];
        }
    }

    return res;
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool Foam::nuclearDataOneEnergy::isAllSameValues
(
    const scalarList& list
) const
{
    const scalar first(list.first());
    forAll(list, idxI)
    {
        if (list[idxI] != first)
        {
            return(false);
        }
    }
    return(true);
}


// ************************************************************************* //
