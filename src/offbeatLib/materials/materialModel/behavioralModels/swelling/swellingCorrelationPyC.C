/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2013 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "swellingCorrelationPyC.H"
#include "addToRunTimeSelectionTable.H"

#include "scalarFieldFieldINew.H"
#include "InterpolateTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(swellingCorrelationPyC, 0);
    addToRunTimeSelectionTable(swellingModel, swellingCorrelationPyC, dictionary);

    const char* swellingCorrelationPyC::group_ = 
        ("behavioralModels::swelling::PyCCorrelation");

    defineParameter(swellingCorrelationPyC, F_epsilonSwelling_, 
        "F_epsilonSwelling", (dimless), 1.0);
        
    defineParameter(swellingCorrelationPyC, delta_epsilonSwelling_, 
        "delta_epsilonSwelling", (dimless), 0.0);
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::swellingCorrelationPyC::swellingCorrelationPyC
(
    const fvMesh& mesh,
    const dictionary& dict,
    const dictionary& baseDict
)
:
    swellingModel(mesh, dict, baseDict),
    fastFluenceName_(dict.lookupOrDefault<word>("fastFluenceName", "fastFluence" )),
    fastFluence_(nullptr),
    sp_(dict.lookupOrDefault("sphereCoordinate", true)),
    fcf_(dict.lookupOrDefault("fluxConversionFactor", 1.0)),
    Ar_(dict.lookup("radialCoefficients")),
    At_(dict.lookup("tangentialCoefficients")),
    phiT_(dict.lookupOrDefault<scalar>("transitionFluence", GREAT)),
    ArHigh_(),
    AtHigh_()
{
    if (phiT_ < GREAT)
    {
        ArHigh_ = scalarField(dict.lookup("radialCoefficientsHigh"));
        AtHigh_ = scalarField(dict.lookup("tangentialCoefficientsHigh"));
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::swellingCorrelationPyC::~swellingCorrelationPyC()
{}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::swellingCorrelationPyC::integral
(
    const scalarField& A,
    const scalar phi
) const
{
    scalar eps = 0;
    forAll(A, i)
    {
        eps += A[i]/(i + 1.0)*pow(phi, i + 1);
    }

    return eps;
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::swellingCorrelationPyC::correct
(
    const scalarField& T,
    const labelList& addr
)
{
    // Check which F and delta should be used
    const dimensionedScalar& F =
    isInUserParameters(this->group(), "F_epsilonSwelling") ?
    this->F_epsilonSwelling() :
    swellingModel::F_epsilonSwelling();

    const dimensionedScalar& delta =
    isInUserParameters(this->group(), "delta_epsilonSwelling") ?
    this->delta_epsilonSwelling() :
    swellingModel::delta_epsilonSwelling();

    const fvMesh& mesh_ = epsilonSwelling_.mesh();

    if(fastFluence_ == nullptr)
    {
        fastFluence_ = &mesh_.lookupObject<volScalarField>(fastFluenceName_);
    }

    symmTensorField& swellingI = epsilonSwelling_.ref();

    const volScalarField& phii = *fastFluence_;

    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];
        //- The model requires 1e25 n/m^2,
        const scalar phi = phii[cellI]*1e4/1e25*fcf_;

        scalar epsilon_r = integral(Ar_, min(phi, phiT_));
        scalar epsilon_t = integral(At_, min(phi, phiT_));

        // High-fluence branch, continuous in strain at phiT_
        if (phi > phiT_)
        {
            epsilon_r += integral(ArHigh_, phi) - integral(ArHigh_, phiT_);
            epsilon_t += integral(AtHigh_, phi) - integral(AtHigh_, phiT_);
        }

        //- Strain in spherical coordinate. Radial strain is firstly given
        symmTensor nominalValue_sphere = epsilon_r * I;
        //- Transverse strain replace the value of raidal strain at yy and zz.
        nominalValue_sphere.yy() = epsilon_t;
        nominalValue_sphere.zz() = epsilon_t;

        if (sp_ == true)
        {
          //Perturb for sensitivity analysis
          nominalValue_sphere = nominalValue_sphere * F.value() 
                            + delta.value() * symmTensor::one; 

          swellingI[cellI] = nominalValue_sphere;
        }
        else
        {
          //*************************coordinate conversion***********************
          //- obtain the coordinate of elements
          const scalar x_coord = mesh_.C()[cellI].x();
          const scalar y_coord = mesh_.C()[cellI].y();
          const scalar z_coord = mesh_.C()[cellI].z();
          //- Radius
          const scalar R = sqrt(pow(x_coord,2)+pow(y_coord,2)+pow(z_coord,2));

          scalar theta, phi_angle;

          //- Calculate the theta and phi in sphere coordinate
          if (R <= 1e-10) //- For the element where its center is the center of the sphere.
          {
            theta = 0.0;
            phi_angle = 0.0;
          }
          else
          {
            theta = acos(z_coord/R);
            phi_angle = atan2(y_coord, x_coord);
          }
          //- Transformation matrix. According to :
          //- https://www.brown.edu/Departments/Engineering/Courses/En221/Notes/Polar_Coords/Polar_Coords.htm
          const tensor T1(sin(theta)*cos(phi_angle), cos(theta)*cos(phi_angle), -sin(phi_angle),
                          sin(theta)*sin(phi_angle), cos(theta)*sin(phi_angle), cos(phi_angle),
                          cos(theta),          -sin(theta),         0.0);
          const tensor T2(sin(theta)*cos(phi_angle), sin(theta)*sin(phi_angle), cos(theta),
                          cos(theta)*cos(phi_angle), cos(theta)*sin(phi_angle), -sin(theta),
                          -sin(phi_angle),           cos(phi_angle),            0.0);

          //inner product
          symmTensor nominalValue = symm(T1 & nominalValue_sphere & T2);
          //*************************coordinate conversion end***********************

          //Perturb for sensitivity analysis
          nominalValue = nominalValue * F.value() + delta.value() * symmTensor::one; 

          swellingI[cellI] = nominalValue;
        }
    }
}


// ************************************************************************* //
