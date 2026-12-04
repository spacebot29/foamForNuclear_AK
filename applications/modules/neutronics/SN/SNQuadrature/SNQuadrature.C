/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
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

#include "SNQuadrature.H"
#include "IOdictionary.H"
#include "IOmanip.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::neutronicsModels::SNQuadrature::legendrePolynomial
(
    const label n,
    const scalar mu
)
{
    switch (n)
    {
        case 0:
            return 1.0;
        case 1:
            return mu;
        case 2:
            return 0.5*(3.0*mu*mu - 1.0);
        case 3:
            return 0.5*(5.0*mu*mu*mu - 3.0*mu);
        case 4:
            return
                (1.0/8.0)*
                (
                    35.0*mu*mu*mu*mu
                -   30.0*mu*mu
                +   3.0
                );
        case 5:
            return
                (1.0/8.0)*
                (
                    63.0*mu*mu*mu*mu*mu
                -   70.0*mu*mu*mu
                +   15.0*mu
                );
        case 6:
            return
                (1.0/16.0)*
                (
                    231.0*mu*mu*mu*mu*mu*mu
                -   315.0*mu*mu*mu*mu
                +   105.0*mu*mu
                -   5
                );
        case 7:
            return
                (1.0/16.0)*
                (
                    429.0*mu*mu*mu*mu*mu*mu*mu
                -   693.0*mu*mu*mu*mu*mu
                +   315.0*mu*mu*mu
                -   35*mu
                );
        default:
            return 0.0;
    }
}


void Foam::neutronicsModels::SNQuadrature::readDirections
(
    const dictionary& quadratureSet
)
{
    Info<< "Reading quadrature set... " << endl;

    label discreteDirectionsOct = nDirections_/8;

    scalarField directionUxOct
    (
        "directionUxOct",
        quadratureSet,
        discreteDirectionsOct
    );
    scalarField directionUyOct
    (
        "directionUyOct",
        quadratureSet,
        discreteDirectionsOct
    );
    scalarField directionUzOct
    (
        "directionUzOct",
        quadratureSet,
        discreteDirectionsOct
    );
    scalarField directionWeightsOct
    (
        "directionWeightsOct",
        quadratureSet,
        discreteDirectionsOct
    );

    vectorField octants(8);
    octants[0] = vector(1.00, 1.00, 1.00);
    octants[1] = vector(-1.0, 1.00, 1.00);
    octants[2] = vector(-1.0, -1.0, 1.00);
    octants[3] = vector(1.00, -1.0, 1.00);
    octants[4] = vector(1.00, 1.00, -1.0);
    octants[5] = vector(-1.0, 1.00, -1.0);
    octants[6] = vector(-1.0, -1.0, -1.0);
    octants[7] = vector(1.00, -1.0, -1.0);

    forAll(octants, octI)
    {
        forAll(directionWeightsOct, directionI)
        {
            const label d = directionI + octI*discreteDirectionsOct;

            directions_[d].x() =
                directionUxOct[directionI] * octants[octI].x();
            directions_[d].y() =
                directionUyOct[directionI] * octants[octI].y();
            directions_[d].z() =
                directionUzOct[directionI] * octants[octI].z();
            weights_[d] = directionWeightsOct[directionI];
        }
    }

    Info<< "Done" << nl << endl;

    Info<< "Checking quadrature consistency" << nl << endl;

    scalar totalDirectionsWeight = 0.0;

    forAll(directions_, directionI)
    {
        totalDirectionsWeight += weights_[directionI];
    }

    Info<< "Normalizing to 1 instead of 4*pi... ";

    weights_ *= 1/totalDirectionsWeight;

    forAll(directions_, directionI)
    {
        directions_[directionI] *= 1/mag(directions_[directionI]);
    }

    Info<< "Done" << endl;

    Info<< "Second checking quadrature consistency... ";

    totalDirectionsWeight = 0.0;
    scalar maxVersorLenght = 0.0;
    scalar minVersorLenght = 2.0;

    forAll(directions_, directionI)
    {
        totalDirectionsWeight += weights_[directionI];
        maxVersorLenght = max(mag(directions_[directionI]),maxVersorLenght);
        minVersorLenght = min(mag(directions_[directionI]),minVersorLenght);
    }

    Info<< "Done" << endl;

    Info<< "Check report:" << nl
        << "    totalDirectionsWeight: " << totalDirectionsWeight << nl
        << "    maxVersorLenght      : " << maxVersorLenght << nl
        << "    minVersorLenght      : " << minVersorLenght << nl
        << endl;
}


void Foam::neutronicsModels::SNQuadrature::calcLegendreMatrices()
{
    Info<< "Calculating Legendre matrices" << nl << endl;

    Info<< "Warning: considering Legendre scattering moments up to 7th at "
        << "maximum." << endl;

    scalarSquareMatrix muMatrix(nDirections_);

    forAll(directions_, directionI)
    {
        forAll(directions_, directionJ)
        {
            muMatrix[directionI][directionJ] =
                directions_[directionI] & directions_[directionJ];
        }
    }

    Info<< "Done\n" << endl;

    const label nMoments = legendreMatrices_.size();
    scalarList maxLegendreIntegral(nMoments);
    scalarList minLegendreIntegral(nMoments);
    scalarList maxAbsLegendreIntegral(nMoments);
    scalarList minAbsLegendreIntegral(nMoments);
    scalar legendreIntegral;
    scalar legendreAbsIntegral;

    forAll(legendreMatrices_, legendreI)
    {
        Info<< "Calculating Legendre matrices... Legendre moment: "
            << legendreI << endl;
        maxLegendreIntegral[legendreI] = -100.0;
        minLegendreIntegral[legendreI] = 100.0;
        maxAbsLegendreIntegral[legendreI] = -100.0;
        minAbsLegendreIntegral[legendreI] = 100.0;

        legendreMatrices_.set
        (
            legendreI,
            new scalarSquareMatrix(nDirections_)
        );
        scalarSquareMatrix& legendreMatrix = legendreMatrices_[legendreI];

        forAll(directions_, directionI)
        {
            legendreIntegral = 0;
            legendreAbsIntegral = 0;
            forAll(directions_, directionJ)
            {
                legendreMatrix[directionI][directionJ] =
                    legendrePolynomial
                    (
                        legendreI,
                        muMatrix[directionI][directionJ]
                    );
                legendreIntegral +=
                    legendreMatrix[directionI][directionJ]
                  * weights_[directionJ]
                  * Foam::constant::mathematical::pi * 4.0;
                legendreAbsIntegral +=
                    fabs(legendreMatrix[directionI][directionJ])
                  * weights_[directionJ]
                  * Foam::constant::mathematical::pi * 4.0;
            }
            maxLegendreIntegral[legendreI] =
                max(maxLegendreIntegral[legendreI],legendreIntegral);
            minLegendreIntegral[legendreI] =
                min(minLegendreIntegral[legendreI],legendreIntegral);
            maxAbsLegendreIntegral[legendreI] =
                max(maxAbsLegendreIntegral[legendreI],legendreAbsIntegral);
            minAbsLegendreIntegral[legendreI] =
                min(minAbsLegendreIntegral[legendreI],legendreAbsIntegral);
        }
    }

    Info<< "Done" << nl << endl;

    Info<< "Consistency report on Legendre Integrals:" << nl
        << "Moment |   Minimum    |   Maximum    | Minimum Abs  |"
        << " Maximum Abs  |    Theory   " << nl
        << "-------|--------------|--------------|--------------|"
        << "--------------|-------------"
        << endl;

    List<scalar> theoreticalLegendreAbsIntegral
    (
        {12.5664, 6.28319, 4.8366, 4.08407, 3.6014, 3.25777, 2.997, 2.79031}
    );

    // Left alignment stays set on the Info stream after the table
    Info.stream().setf(ios_base::left);

    forAll(legendreMatrices_, legendreI)
    {
        Info<< "P" << setw(5) << legendreI << " | "
            << setw(12) << minLegendreIntegral[legendreI] << " | "
            << setw(12) << maxLegendreIntegral[legendreI] << " | "
            << setw(12) << minAbsLegendreIntegral[legendreI] << " | "
            << setw(12) << maxAbsLegendreIntegral[legendreI] << " | "
            << setw(12) << theoreticalLegendreAbsIntegral[legendreI]
            << endl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::SNQuadrature::SNQuadrature
(
    const fvMesh& mesh,
    const label nLegendreMoments
)
:
    nDirections_(0),
    directions_(),
    weights_(),
    legendreMatrices_(nLegendreMoments)
{
    // legendrePolynomial() and the theoretical integrals of the report end
    // at order 7
    if (nLegendreMoments > 8)
    {
        FatalErrorInFunction
            << "legendreMoments " << nLegendreMoments - 1 << " in constant/"
            << mesh.name() << "/neutronicsProperties: SNNeutronics has the"
            << " Legendre polynomials up to order 7, so legendreMoments must"
            << " be between 0 and 7" << nl
            << exit(FatalError);
    }

    const IOdictionary quadratureSet
    (
        IOobject
        (
            "quadratureSet",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    nDirections_ =
        8*quadratureSet.getOrDefault<label>("discreteDirectionsOct", 1);
    directions_.setSize(nDirections_);
    weights_.setSize(nDirections_);

    readDirections(quadratureSet);
    calcLegendreMatrices();
}


// ************************************************************************* //
