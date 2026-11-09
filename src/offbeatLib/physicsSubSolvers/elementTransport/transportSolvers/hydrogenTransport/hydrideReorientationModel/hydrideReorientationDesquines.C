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

#include "hydrideReorientationDesquines.H"
#include "addToRunTimeSelectionTable.H"
#include "globalFieldLists.H"
#include "zeroGradientFvPatchFields.H"
#include "fundamentalConstants.H"

// * * * * * * * * * * * * * Static Data Member  * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(hydrideReorientationDesquines, 0);
    addToRunTimeSelectionTable
    (
        hydrideReorientationModel, 
        hydrideReorientationDesquines, 
        dictionary
    );
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::hydrideReorientationDesquines::hydrideReorientationDesquines
(
    const fvMesh& mesh,
    const dictionary& lawDict
)
:
    hydrideReorientationModel(mesh, lawDict),
    sigma0_
    (
        IOobject
        (
            "sigma0",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimPressure, 0.0),
        calculatedFvPatchField<scalar>::typeName
    ),
    sigma100_
    (
        IOobject
        (
            "sigma100",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimPressure, 0.0),
        calculatedFvPatchField<scalar>::typeName
    ),
    fractionalHydridesChange_
    (
        IOobject
        (
            "fractionalHydridesChange",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimless, 0.0),
        zeroGradientFvPatchField<scalar>::typeName
    ),
    dissolutionT_
    (
        IOobject
        (
            "T_tssd",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("", dimTemperature, 0.0),
        calculatedFvPatchField<scalar>::typeName
    )
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::hydrideReorientationDesquines::~hydrideReorientationDesquines()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::hydrideReorientationDesquines::correctReorientation
(
    const labelList& addr,
    const TSSdModel& TSSd
)
{
    if (!mesh_.foundObject<volSymmTensorField>("sigmaCyl"))
    {
        FatalErrorInFunction
            << "Hydride reorientation needs the cylindrical stress sigmaCyl: "
            << "set cylindricalStress on in the mechanicsSolver dictionary."
            << abort(FatalError);
    }

    const volScalarField& T_(mesh_.lookupObject<volScalarField>("T"));
    const volScalarField& Ctot_(mesh_.lookupObject<volScalarField>("Ctot"));
    const volScalarField& Cpp_(mesh_.lookupObject<volScalarField>("Cpp"));
    const volScalarField& Cpp0 = Cpp_.oldTime();

    const volSymmTensorField& sigmaCyl_
    (
        mesh_.lookupObject<volSymmTensorField>("sigmaCyl")
    );

    // Hoop component of the stress (Pa)
    const scalarField sigmaHoop_(sigmaCyl_.primitiveField().component(symmTensor::YY));

    const volScalarField& OldRadialHydrides = radialHydrides_.oldTime();
    const volScalarField& OldFracRHy =  radialFraction_.oldTime();

    forAll(addr, addrI)
    {    
        const label cellI = addr[addrI];

        // Hydrides precipitated (> 0) or dissolved (< 0) in this time step
        const scalar hydrideChange = Cpp_[cellI] - Cpp0[cellI];

        fractionalHydridesChange_[cellI] = 0;

        if (hydrideChange < 0)
        {
            // Radial and circumferential hydrides dissolve in proportion
            fractionalHydridesChange_[cellI] = hydrideChange*OldFracRHy[cellI];
        }
        else if (sigmaHoop_[cellI] > 0 && hydrideChange > 0)
        {
            //- Stress value for 100% radial hydrides (MPa)
            sigma100_[cellI] = 65*(1- exp(-Ctot_[cellI]/65)) + 110;

            // Temperature at which Ctot is dissolved during heat-up (°C)
            dissolutionT_[cellI] = TSSd.dissolutionTemperature(Ctot_[cellI]) - 273.15;

            //- Threshold stress value for radial reorientation (MPa)
            sigma0_[cellI] = 0.02*Ctot_[cellI] - 0.3862*min(T_[cellI]-273.15, dissolutionT_[cellI]) + 186.9;

            fractionalHydridesChange_[cellI] =  (sigmaHoop_[cellI]/1e6  - sigma0_[cellI]) / (sigma100_[cellI] - sigma0_[cellI]) * hydrideChange;
            if(sigmaHoop_[cellI]/1e6 < sigma0_[cellI])
            {
                fractionalHydridesChange_[cellI] = 0;
            }
            else if(sigmaHoop_[cellI]/1e6 > sigma100_[cellI])
            {
                fractionalHydridesChange_[cellI] = hydrideChange;
            }
        }

        radialHydrides_[cellI] = OldRadialHydrides[cellI] + fractionalHydridesChange_[cellI];
        if (radialHydrides_[cellI] <= 0)
        {
            radialHydrides_[cellI] = 0;
        }

        if (Cpp_[cellI] <= 0)
        {
            radialFraction_[cellI] = 0;
        } 
        else
        {
            radialFraction_[cellI] = radialHydrides_[cellI]/Cpp_[cellI];
        }

        if (radialFraction_[cellI] > 1)
        {
            radialFraction_[cellI] = 1;
        }
        else if (radialFraction_[cellI] <= 0)
        {
            radialFraction_[cellI] = 0;
        }
    }
    radialFraction_.correctBoundaryConditions();
    radialHydrides_.correctBoundaryConditions();
}

// ************************************************************************ //
