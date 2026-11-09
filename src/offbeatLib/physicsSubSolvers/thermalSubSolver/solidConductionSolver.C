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

#include "solidConductionSolver.H"
#include "zeroGradientFvPatchField.H"
#include "calculatedFvPatchField.H"
#include "fvm.H"
#include "fvc.H"
#include "typeInfo.H"
#include "addToRunTimeSelectionTable.H"


// * * * * * * * * * * * * * Static Data Member  * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(solidConductionSolver, 0);
    addToRunTimeSelectionTable
    (
        thermalSubSolver, 
        solidConductionSolver, 
        dictionary
    );
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solidConductionSolver::solidConductionSolver
(
    const fvMesh& mesh,
    materials& mat,
    const dictionary& thermalDict
)
:
    thermalSubSolver(mesh, mat, thermalDict),
    Q_(nullptr),
    hGap_
    (
        IOobject
        (
            "hGap",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar("hGap", dimless, 0)
    ),
    kTensor_(nullptr)
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //
void Foam::solidConductionSolver::correct()
{
    if(Q_ == nullptr)
    {
        if(mesh_.foundObject<volScalarField>("Q"))
        {
            Q_ = &mesh_.lookupObject<volScalarField>("Q");
        }
    }
    
    // Maximum inner iterations
    const int nCorrectors = thermalSubSolver::nCorrectors(T_.name());

    int nInnerIter = 0;

    bool convergedInner(false);

    do
    {
        T_.storePrevIter();
        
        //- Correct the thermoMech properties
        mat_.correctThermoMechProperties(); 
        
        volScalarField rhoCp("rhoCp", mat_.rho()*mat_.Cp());

        // Large strain: deformation gradient from the mesh to the current
        // configuration (F total Lagrangian, relF updated Lagrangian)
        const bool updatedMesh = mesh_.foundObject<fvMesh>("referenceMesh");
        const word FName(updatedMesh ? "relF" : "F");

        if (mesh_.foundObject<volTensorField>(FName))
        {
            const volTensorField& F = mesh_.lookupObject<volTensorField>(FName);
            const volTensorField Finv(inv(F));
            const volScalarField J(det(F));

            // Heat flux through the current face area (Nanson) with the
            // current gradient: q.n da = -(J k F^-1 F^-T grad0(T)).N dA
            if (!kTensor_.valid())
            {
                kTensor_.reset
                (
                    new volTensorField
                    (
                        IOobject
                        (
                            "kTensor",
                            mesh_.time().timeName(),
                            mesh_,
                            IOobject::NO_READ,
                            IOobject::NO_WRITE
                        ),
                        J*mat_.k()*(Finv & Finv.T())
                    )
                );
            }
            else
            {
                kTensor_() = J*mat_.k()*(Finv & Finv.T());
            }

            kTensor_().correctBoundaryConditions();

            // Updated Lagrangian: rho is the current density
            if (updatedMesh)
            {
                rhoCp *= J;
            }
        }

        // Heat conduction equation
        fvScalarMatrix TEqn
        (
            kTensor_.valid()
          ? fvm::ddt(rhoCp, T_)
          - fvm::laplacian
            (
                kTensor_(),
                T_,
                "laplacian(" + mat_.k().name() + ',' + T_.name() + ')'
            )
          : fvm::ddt(rhoCp, T_) - fvm::laplacian(mat_.k(), T_)
        );

        if(Q_ != nullptr)
        {
            // Optional heat source.
            // Since the equation is built without an explicit RHS, the source term
            // is applied by subtracting it from the LHS:  LHS = Q  ⇔  LHS - Q = 0.
            TEqn -= *Q_;
        }
        
        // Relax equation    
        TEqn.relax();
        
        // Compute residual
        residual_ = TEqn.solve().max().initialResidual();

        // Compute gradT_
        computeGradT();

        if(calculateEnthalpy_)
        {
            calcEnthalpy();
        }
       
        // Relax T field
        T_.relax();

        if (heatFluxSummary_)
        {
            calcHeatFlux(TEqn.flux());
        }

        // Calculate a different residual based on the relative change of T
        scalar denom =
        gMax(mag(T_.primitiveField() - T_.oldTime().primitiveField()));

        absErr_ =
        gMax(mag(T_.primitiveField() - T_.prevIter().internalField()));

        if (denom < SMALL)
        {
            denom = max(gMax(mag(T_.primitiveField())), SMALL);
        }

        relResidual_ = absErr_/denom;

        if(denom < 1e-5)
        {
            relResidual_ = VSMALL;
        }

        Info << "relResidualT is " << relResidual_ << endl;
        Info << "absErrT is " << absErr_ << endl;

        convergedInner = converged(residual_, relResidual_, absErr_);

        // Store initial residual after first inner iteration
        if(nInnerIter==0)
        {
            initialResidual_ = residual_;
        }

        nInnerIter++;

    } while 
    (
        not(convergedInner)  
        && nInnerIter < nCorrectors 
    );

    Info << endl;
}

// ************************************************************************* //
