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

#include "electricalConduction.H"
#include "addToRunTimeSelectionTable.H"
#include "zeroGradientFvPatchFields.H"
#include "fvm.H"
#include "fvc.H"
#include "findRefCell.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(electricalConduction, 0);
    addToRunTimeSelectionTable
    (
        solver,
        electricalConduction,
        dynamicFvMesh
    );
}
}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

Foam::scalar Foam::solvers::electricalConduction::uniformT
(
    const fvMesh& mesh
) const
{
    // Non-const: reading the header updates the object
    IOobject TIO
    (
        "T",
        mesh.time().timeName(),
        mesh,
        IOobject::MUST_READ
    );

    if (TIO.typeHeaderOk<volScalarField>(true))
    {
        // T is read: the uniform value is not used
        return 0;
    }

    scalar Tu = 0;
    if (!sigmaModel_->readIfPresent("uniformT", Tu))
    {
        // Only a constant sigma can do without a temperature
        const scalarList coeffs(sigmaModel_->get<scalarList>("sigmaCoeffs"));

        for (label i = 1; i < coeffs.size(); ++i)
        {
            if (coeffs[i] != 0)
            {
                FatalIOErrorInFunction(*sigmaModel_)
                    << "sigma depends on T in region " << mesh.name()
                    << ", which has no field T: give " << TIO.objectPath()
                    << " (e.g. mapped from a thermal region) or the entry"
                    << " uniformT [K] in sigmaProperties"
                    << exit(FatalIOError);
            }
        }
    }

    return Tu;
}


void Foam::solvers::electricalConduction::solvePotential()
{
    // T may have been mapped from a thermal region since the last solve
    sigmaModel_->correct(T_);
    const volScalarField& sigma = sigmaModel_->sigma();

    fvScalarMatrix PotEqn
    (
        fvm::laplacian(sigma, Pot_)
    );

    // The reference cell is -1 on the ranks that do not hold it
    PotEqn.setReference(PotRefCell_, PotRefValue_);

    residual_ = PotEqn.solve().initialResidual();

    if (J_)
    {
        // Face currents J.S = -sigma grad(Pot).S from the fluxes of the
        // potential equation: conservative in each cell
        const surfaceScalarField faceCurrent(-PotEqn.flux());
        J_.ref() = fvc::reconstruct(faceCurrent);
        J_->correctBoundaryConditions();
    }

    Pot_.correctBoundaryConditions();

    if (jouleHeating_)
    {
        jouleHeating_.ref() = ((*J_) & (*J_))/sigma;
        jouleHeating_->correctBoundaryConditions();
    }

    if (lorentzForce_)
    {
        lorentzForce_.ref() = (*J_) ^ (*B0_);
        lorentzForce_->correctBoundaryConditions();
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::electricalConduction::electricalConduction
(
    dynamicFvMesh& mesh
)
:
    solver(mesh),
    sigmaModel_(new Foam::sigmaModel(mesh)),
    T_
    (
        IOobject
        (
            "T",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimTemperature, uniformT(mesh)),
        zeroGradientFvPatchScalarField::typeName
    ),
    Pot_
    (
        IOobject
        (
            "Pot",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),
    controls_(mesh.solutionDict().subOrEmptyDict("electricalConduction")),
    tightPotentialCoupling_
    (
        controls_.getOrDefault<bool>("tightPotentialCoupling", false)
    ),
    PotRefCell_(-1),
    PotRefValue_(0),
    residual_(0)
{
    // Only an isolated wall needs a reference (PotRefCell or PotRefPoint,
    // and PotRefValue, in the electricalConduction dictionary), as
    // onePhaseMHD: a coupled wall takes the level from its neighbour
    if (Pot_.needReference())
    {
        if
        (
            !(controls_.found("PotRefCell") || controls_.found("PotRefPoint"))
         || !controls_.found("PotRefValue")
        )
        {
            FatalIOErrorInFunction(controls_)
                << "The potential Pot of region " << mesh.name()
                << " needs a reference level: none of its boundary"
                << " conditions fixes a value (fixedValue, or"
                << " electricallyCoupledMixed at an interface with another"
                << " region), so Pot is defined only up to a constant. This"
                << " is the case for an isolated wall." << nl
                << "    Give PotRefCell (a cell label) or PotRefPoint (a point),"
                << " and PotRefValue [V], in the electricalConduction"
                << " dictionary of " << mesh.solution().objectRelPath()
                << ", e.g." << nl
                << "    electricalConduction { PotRefCell 0; PotRefValue 0; }"
                << exit(FatalIOError);
        }

        setRefCell(Pot_, controls_, PotRefCell_, PotRefValue_);
    }

    // Write T only if it was read (e.g. mapped from a thermal region)
    const bool Tread
    (
        IOobject
        (
            "T",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ
        ).typeHeaderOk<volScalarField>(true)
    );

    if (Tread)
    {
        T_.writeOpt(IOobject::AUTO_WRITE);
        Info<< "electricalConduction: sigma(T) from the field T" << endl;
    }
    else if (sigmaModel_->found("uniformT"))
    {
        Info<< "electricalConduction: no field T, sigma at the uniform"
            << " temperature " << gMax(T_.primitiveField()) << " K"
            << endl;
    }
    else
    {
        // Neither T nor uniformT: uniformT() has checked that sigma does not
        // depend on T, i.e. sigma is the first coefficient
        Info<< "electricalConduction: no field T, constant sigma "
            << sigmaModel_->get<scalarList>("sigmaCoeffs").first() << " S/m"
            << endl;
    }

    const bool wantJoule
    (
        sigmaModel_->getOrDefault<bool>("jouleHeating", false)
    );
    const bool wantLorentz
    (
        sigmaModel_->getOrDefault<bool>("lorentzForce", false)
    );

    if (wantJoule || wantLorentz)
    {
        // The face currents come from the fluxes of the potential equation
        mesh.setFluxRequired(Pot_.name());

        J_.reset
        (
            new volVectorField
            (
                IOobject
                (
                    "J",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedVector(dimCurrent/dimArea, Zero),
                zeroGradientFvPatchVectorField::typeName
            )
        );
    }

    if (wantJoule)
    {
        jouleHeating_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "jouleHeating",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimPower/dimVolume, Zero),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    if (wantLorentz)
    {
        B0_.reset
        (
            new volVectorField
            (
                IOobject
                (
                    "B0",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                ),
                mesh
            )
        );

        lorentzForce_.reset
        (
            new volVectorField
            (
                IOobject
                (
                    "lorentzForce",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedVector(dimForce/dimVolume, Zero),
                zeroGradientFvPatchVectorField::typeName
            )
        );
    }

    if (tightPotentialCoupling_)
    {
        Info<< "electricalConduction: the potential is also solved in the"
            << " tightly coupled sweeps of the region loop" << endl;
    }

    // sigma must be valid before the neighbouring regions evaluate their
    // coupled potential conditions
    sigmaModel_->correct(T_);

    Info<< endl;
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::electricalConduction::correctPhysics()
{
    solvePotential();
}


void Foam::solvers::electricalConduction::correctTightlyCoupledPhysics()
{
    if (tightPotentialCoupling_)
    {
        solvePotential();
    }
    else
    {
        // No potential solve in this call: nothing to report
        residual_ = 0;
    }
}


// ************************************************************************* //
