// ************************************************************************* //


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

#include "rheologyByMaterial.H"
#include "zeroGradientFvPatchField.H"
#include "addToRunTimeSelectionTable.H"
#include "emptyFvPatchFields.H"
#include "gapGasModel.H"

#include "Time.H"
#include "regionCoupledOFFBEATFvPatch.H"
#include "PrimitivePatchInterpolation.H"

#include "fvc.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(rheologyByMaterial, 0);
    addToRunTimeSelectionTable
    (
        rheology, 
        rheologyByMaterial, 
        dictionary
    );
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //

// A convex function of the friction force is stored by its derivative, as
// linear pieces in increasing order: piece i spans [xl_i, xr_i], with the
// derivative d0_i at xl_i and the slope k_i
namespace
{

// Minimum point of the function: first piece where the derivative reaches 0
Foam::scalar argminPieces
(
    const Foam::DynamicList<Foam::scalar>& xl,
    const Foam::DynamicList<Foam::scalar>& xr,
    const Foam::DynamicList<Foam::scalar>& d0,
    const Foam::DynamicList<Foam::scalar>& k
)
{
    forAll(xl, i)
    {
        if (d0[i] >= 0)
        {
            return xl[i];
        }

        if (d0[i] + k[i]*(xr[i] - xl[i]) >= 0)
        {
            return xl[i] - d0[i]/k[i];
        }
    }

    return xr[xr.size() - 1];
}


// Best value within a distance c: the part left of the minimum moves left
// by c, the part right of it moves right by c, a flat piece fills the gap
void spreadPieces
(
    Foam::DynamicList<Foam::scalar>& xl,
    Foam::DynamicList<Foam::scalar>& xr,
    Foam::DynamicList<Foam::scalar>& d0,
    Foam::DynamicList<Foam::scalar>& k,
    const Foam::scalar c
)
{
    if (c <= 0)
    {
        return;
    }

    const Foam::scalar u = argminPieces(xl, xr, d0, k);

    Foam::DynamicList<Foam::scalar> nxl(xl.size() + 2);
    Foam::DynamicList<Foam::scalar> nxr(xl.size() + 2);
    Foam::DynamicList<Foam::scalar> nd0(xl.size() + 2);
    Foam::DynamicList<Foam::scalar> nk(xl.size() + 2);

    forAll(xl, i)
    {
        if (xl[i] < u)
        {
            nxl.append(xl[i] - c);
            nxr.append(Foam::min(xr[i], u) - c);
            nd0.append(d0[i]);
            nk.append(k[i]);
        }
    }

    nxl.append(u - c);
    nxr.append(u + c);
    nd0.append(0);
    nk.append(0);

    forAll(xl, i)
    {
        if (xr[i] > u)
        {
            const Foam::scalar x0 = Foam::max(xl[i], u);

            nxl.append(x0 + c);
            nxr.append(xr[i] + c);
            nd0.append(d0[i] + k[i]*(x0 - xl[i]));
            nk.append(k[i]);
        }
    }

    xl.transfer(nxl);
    xr.transfer(nxr);
    d0.transfer(nd0);
    k.transfer(nk);
}


// Restrict the domain to x <= U; if U lies below the whole domain, only its
// lowest point is kept (the bound gives way)
void restrictPieces
(
    Foam::DynamicList<Foam::scalar>& xl,
    Foam::DynamicList<Foam::scalar>& xr,
    Foam::DynamicList<Foam::scalar>& d0,
    Foam::DynamicList<Foam::scalar>& k,
    const Foam::scalar U
)
{
    Foam::label n(0);

    forAll(xl, i)
    {
        if (xl[i] <= U && (Foam::min(xr[i], U) > xl[i] || n == 0))
        {
            xl[n] = xl[i];
            xr[n] = Foam::min(xr[i], U);
            d0[n] = d0[i];
            k[n] = k[i];
            n++;
        }
    }

    // A point piece is kept only while nothing longer follows it
    if (n > 1 && xr[0] <= xl[0])
    {
        for (Foam::label i = 1; i < n; i++)
        {
            xl[i - 1] = xl[i];
            xr[i - 1] = xr[i];
            d0[i - 1] = d0[i];
            k[i - 1] = k[i];
        }
        n--;
    }

    if (n == 0)
    {
        xr[0] = xl[0];
        n = 1;
    }

    xl.setSize(n);
    xr.setSize(n);
    d0.setSize(n);
    k.setSize(n);
}

} // End anonymous namespace


Foam::scalarField Foam::rheologyByMaterial::coulombFrictionForce
(
    const scalarField& S,
    const scalarField& w,
    const scalarField& c,
    const scalarField& U,
    const bool bounded
)
{
    const label n = S.size();

    scalarField T(n, 0.0);

    if (n == 0)
    {
        return T;
    }

    // Down the stack: best cost of the slices above as a function of T at
    // the current centre (above the top slice only T = 0 is allowed)
    DynamicList<scalar> xl(1, 0.0);
    DynamicList<scalar> xr(1, 0.0);
    DynamicList<scalar> d0(1, 0.0);
    DynamicList<scalar> k(1, 0.0);

    // Best T at the centre above for the slices above alone
    scalarField uAbove(n, 0.0);

    for (label j = 0; j < n; j++)
    {
        uAbove[j] = argminPieces(xl, xr, d0, k);

        spreadPieces(xl, xr, d0, k, c[j]);

        forAll(xl, i)
        {
            d0[i] += w[j]*(xl[i] - S[j]);
            k[i] += w[j];
        }

        if (bounded)
        {
            restrictPieces(xl, xr, d0, k, U[j]);
        }
    }

    // Back up the stack: each centre takes its best value within reach of
    // the one below
    T[n - 1] = argminPieces(xl, xr, d0, k);

    for (label j = n - 1; j > 0; j--)
    {
        T[j - 1] = min(max(uAbove[j], T[j] - c[j]), T[j] + c[j]);
    }

    return T;
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::rheologyByMaterial::rheologyByMaterial
(
    const fvMesh& mesh,
    materials& mat,
    const dictionary& rheologyDict
)
:
    rheology(mesh, mat, rheologyDict),
    precision_(0),
    maxIterSpring_(10000),
    springModulus_(0),
    springPreCompression_(0),
    mapper_(nullptr),
    frictionCoeff_(0),
    frictionModel_("penalty"),
    penaltyScaleFactFriction_(0.001),
    frictionSaturationPressure_(1e6),
    timeCheck_(0),
    relax_(1.0),
    pressureOnSliceArea_(false),
    fuelColumnTension_(false),
    springForce_(),
    pressureForce_(),
    frictionForce_(),
    slip0_(),
    slip_(),
    epsilonZRelax_(),
    capacityRelax_(),
    stickRelaxation_(false),
    stickRelax_(),
    capacityResidual_(0),
    frictionTolerance_(1e-3)
{
    lawsList_.clear();
    lawsList_.resize(mat_.materialsList().size());

    if(modifiedPlaneStrain_)
    {
        precision_ = 
        rheologyDict_.lookupOrDefault<scalar>("precisionSpring", 1e-6);

        maxIterSpring_ =
        rheologyDict_.lookupOrDefault<label>("maxIterSpring", 10000);

        springModulus_ = 
        rheologyDict_.lookupOrDefault<scalar>("springModulus", 3.5e3);  

        springPreCompression_ = 
        rheologyDict_.lookupOrDefault<scalar>("springPreCompression", 0.0);  

        frictionCoeff_ = 
        rheologyDict_.lookupOrDefault<scalar>("frictionCoefficient", 0.0);

        frictionModel_ =
        rheologyDict_.lookupOrDefault<word>("frictionModel", "penalty");

        if (frictionModel_ != "penalty" && frictionModel_ != "tied")
        {
            FatalIOErrorInFunction(rheologyDict_)
                << "Unknown frictionModel " << frictionModel_ << nl
                << "Valid options are: penalty, tied"
                << exit(FatalIOError);
        }

        penaltyScaleFactFriction_ =
        rheologyDict_.lookupOrDefault<scalar>("penaltyFriction", 0.001);

        frictionSaturationPressure_ = 
        rheologyDict_.lookupOrDefault<scalar>("frictionSaturationPressure", 1e6);

        relax_ = 
        rheologyDict_.lookupOrDefault<scalar>("relax", 1.0);

        // Old keyword: the tied friction force is not relaxed between calls
        if (rheologyDict_.found("frictionRelax"))
        {
            WarningInFunction
                << "Keyword frictionRelax is no longer used and is ignored."
                << endl;
        }

        fuelColumnTension_ =
        rheologyDict_.lookupOrDefault<bool>("fuelColumnTension", false);

        frictionTolerance_ =
        rheologyDict_.lookupOrDefault<scalar>("frictionTolerance", 1e-3);

        pressureOnSliceArea_ =
        rheologyDict_.lookupOrDefault<bool>("pressureOnSliceArea", false);

        stickRelaxation_ =
        rheologyDict_.lookupOrDefault<bool>("stickRelaxation", false);


#ifdef OPENFOAMFOUNDATION        
        // Read fluid pressure list
        fluidPressureList_.set
        ( 
            new Function1s::Table<scalar>
            (
                "coolantPressureList", rheologyDict_.subDict("coolantPressureList")
            )
        );    
#elif OPENFOAMESI
        // Read fluid pressure list
        fluidPressureList_.reset
        ( 
            Function1<scalar>::New
            (
                "table", rheologyDict_.subDict("coolantPressureList"), "table"
            )
        ); 
#endif            
    }
    
    forAll(mat_.materialsList(), i)
    {
        const materialModel& materialI(mat_.materialsList()[i]);

        const word& matName(materialI.name());
        const dictionary& materialModelDict(materialI.materialModelDict());
        
        Info << "     For material " << matName << ": " << endl;
        
        lawsList_.set
        (
            i,
            constitutiveLaw::New
            (
                mesh_,
                materialModelDict
            )
        );

        Info << endl;
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::rheologyByMaterial::~rheologyByMaterial()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::rheologyByMaterial::correct
(
    volSymmTensorField& sigma, 
    volSymmTensorField& epsilon,
    volVectorField& D
)
{        
    const labelListList& matAddrList(mat_.matAddrList());

    if(thermalExpansion_)
    {
        epsTh_ = mat_.thermalExpansion();

        if(mesh_.foundObject<surfaceScalarField>("multiMaterialWeightsEps"))
        {
            surfaceScalarField w = mesh_.lookupObject<surfaceScalarField>("multiMaterialWeightsEps");

            forAll(epsTh_.boundaryField(), patchi)
            {
                if (!epsTh_.boundaryField()[patchi].coupled())
                {
                    const labelList faceCells = mesh_.boundary()[patchi].faceCells();
                    symmTensorField epsThi(epsTh_.internalField(), faceCells);
                    const scalarField wb = w.boundaryField()[patchi];
                    symmTensorField& epsThb = epsTh_.boundaryFieldRef()[patchi];
                    epsThb = (1-wb)*epsThb + wb*epsThi;
                }
            }    
        }
    }


    // For planeStress or modifiedPlaneStrain, correct strain in the out of 
    // plane direction
    if (planeStress_)
    {
        if (mesh_.solutionD()[vector::Z] > -1)
        {            
            FatalErrorInFunction()
                << "For planeStress, this material law assumes the empty "
                << "direction is the Z direction!" << exit(FatalError);
        }

        correctPlaneStress(epsilon);
    }
    else if(modifiedPlaneStrain_)
    {        
        if (mesh_.solutionD()[vector::Z] > -1)
        {
            
            FatalErrorInFunction()
                << "For modifiedPlaneStrain, this material law assumes the empty "
                << "direction is the Z direction!" << exit(FatalError);
        }

        correctModifiedPlaneStrain(epsilon, D);
    }


    if(mesh_.foundObject<surfaceScalarField>("multiMaterialWeightsEps"))
    {
        surfaceScalarField w = mesh_.lookupObject<surfaceScalarField>("multiMaterialWeightsEps");

        forAll(additionalStrain_.boundaryField(), patchi)
        {
            if (!additionalStrain_.boundaryField()[patchi].coupled())
            {
                const labelList faceCells = mesh_.boundary()[patchi].faceCells();
                symmTensorField additionalStrain_i(additionalStrain_.internalField(), faceCells);
                const scalarField wb = w.boundaryField()[patchi];
                symmTensorField& additionalStrain_b = additionalStrain_.boundaryFieldRef()[patchi];
                additionalStrain_b = (1-wb)*additionalStrain_b + wb*additionalStrain_i;
            }
        }    
    }
    // Set elastic strain tensor
    epsEl_ = epsilon - additionalStrain_;

    // Subtract thermal strain
    if(thermalExpansion_)
    {
        epsEl_ -= epsTh_;
    }  

    volScalarField sigmaHydExplicit(sigmaHyd_);
    
    // Correct the elastic strain tesnor removing oldTime copmonents of plastic
    // strains and the damage (crack) strain
    forAll(mat_.materialsList(), i)
    {       
        const labelList& addr(matAddrList[i]);
        lawsList_[i].correctEpsilonEl(epsEl_, addr);
        mat_.materialsListRef()[i].correctDamageEpsilonEl(epsEl_);
    }
    
    // Correct material rheology laws. It calculates the hydrostatic and deviatoric
    // component of the stress and it updates the elastic strain component.
    // Update damage models where nedded.
    forAll(mat_.materialsList(), i)
    {        
        const labelList& addr(matAddrList[i]);
        lawsList_[i].correct(sigmaHydExplicit, sigmaDev_, epsEl_, addr);
        mat_.materialsListRef()[i].correctDamage(sigmaHydExplicit, sigmaDev_, epsEl_);
    }

    if(solvePressureEqn_)
    {
        solvePressureEqn(sigmaHydExplicit);
    }
    else
    {
        sigmaHyd_ = sigmaHydExplicit;
    }

    // Calculate sigma from combination of sigmaHyd and sigmaDev.
    forAll(mat_.materialsList(), i)
    {
        const labelList& addr(matAddrList[i]);
        lawsList_[i].updateStress(sigma, sigmaHyd_, sigmaDev_, addr);
    }

    sigma.correctBoundaryConditions();
}


void Foam::rheologyByMaterial::updateTotalFields()
{

    const labelListList& matAddrList(mat_.matAddrList());

    forAll(mat_.materialsList(), i)
    {
        const labelList& addr(matAddrList[i]);
        lawsList_[i].updateTotalFields(addr);
    }       
}


Foam::volSymmTensorField Foam::rheologyByMaterial::getLawsAdditionalStrain()
{
    volSymmTensorField lawsAdditionalStrain
    (
        IOobject
        (
            "lawsAdditionalStrain",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedSymmTensor("lawsAdditionalStrain", dimless, symmTensor::zero),
        calculatedFvPatchField<scalar>::typeName
    );

    const labelListList& matAddrList(mat_.matAddrList());

    forAll(mat_.materialsList(), i)
    {
        const labelList& addr(matAddrList[i]);
        lawsList_[i].correctAdditionalStrain(lawsAdditionalStrain, addr);
        mat_.materialsListRef()[i].correctDamageAdditionalStrain
        (
            lawsAdditionalStrain
        );
    }

    return lawsAdditionalStrain;
}


void Foam::rheologyByMaterial::correctPlaneStress
(
    volSymmTensorField& epsilon
)
{
    volScalarField nu("nu", mat_.nu());

    // Get additional strains defined by the constitutive mechanical laws
    volSymmTensorField lawsAdditionalStrain
    (
        getLawsAdditionalStrain()
    );

    epsilon.replace
    (
        symmTensor::ZZ,
       -(nu/(1-nu))
       *(epsilon.component(symmTensor::XX) + epsilon.component(symmTensor::YY))
       +(nu/(1-nu))
       *
       (
            additionalStrain_.component(symmTensor::XX) +
            additionalStrain_.component(symmTensor::YY) + 
            lawsAdditionalStrain.component(symmTensor::XX) + 
            lawsAdditionalStrain.component(symmTensor::YY)
        )
       +(
            additionalStrain_.component(symmTensor::ZZ) +
            lawsAdditionalStrain.component(symmTensor::ZZ)
        )
    );

    if(thermalExpansion_)
    {
        epsilon.replace
        (
            symmTensor::ZZ,
            epsilon.component(symmTensor::ZZ)
           +(nu/(1-nu))
           *(epsTh_.component(symmTensor::XX) + epsTh_.component(symmTensor::YY))
           +(epsTh_.component(symmTensor::ZZ))
        );
    }

    // const labelListList& matAddrList(mat_.matAddrList());

    // forAll(mat_.materialsList(), i)
    // {
    //     const labelList& addr(matAddrList[i]);
    //     lawsList_[i].correctAxialStrain(epsilon, addr);
    // }
}


void Foam::rheologyByMaterial::correctModifiedPlaneStrain
(
    volSymmTensorField& epsilon,
    volVectorField& D
)
{
    // Modified plane strain (slice-based axial equilibrium)
    //
    // We enforce axial force balance per slice (cellZone) by solving for a
    // slice-uniform axial strain epsZ (= epsilon.zz()) such that:
    //
    //   ∫_slice sigmaZ dA = F_spring + F_pressure + F_friction
    //
    // where F_friction is the fuel-clad friction accumulated from the top of
    // the column down to the slice centre (the tube passes it downwards).
    //
    // With isotropic linear elasticity and “additional strains” (thermal, inelastic,
    // etc.), the axial stress can be written in the form:
    //
    //   sigmaZ = (2*mu + lambda)*epsZ  - (2*mu + lambda)*epsAddZ  + lambda*(epsElX + epsElY)
    //
    // Assuming epsZ is constant within each slice, we replace surface integrals by
    // slice averages times area. The slice area is obtained from geometry as:
    //
    //   A_slice = V_slice / (angularFraction * H_slice)
    //
    // This yields an explicit expression for epsZ_slice as a function of slice-averaged
    // material fields and external axial forces (spring / gas / friction). Because
    // forces depend on the axial displacement (and displacement depends on epsZ),
    // we iterate with relaxation until the average axial force converges.

    const scalar pi = Foam::constant::mathematical::pi;

    if (!mesh_.foundObject<sliceMapper>("sliceMapper"))
    {
        return;
    }

    if (mapper_ == nullptr)
    {
        mapper_ = &mesh_.lookupObject<sliceMapper>("sliceMapper");
    }

    // Gap gas pressure contribution (top/bottom force balance)
    const gapGasModel& gapGas =
        mesh_.lookupObject<gapGasModel>("gapGas");

    const globalOptions& globalOpt =
        mesh_.lookupObject<globalOptions>("globalOptions");

    // Angular fraction used to scale slice quantities to the 360° rod
    const scalar angularFraction = globalOpt.angularFraction();
    
    // Pin direction
    const vector pinDirection = globalOpt.pinDirection();

    // Number of slices (equivalent to cellZones)
    const int nSlices = mapper_->nSlices();

    if (nSlices <= 0)
    {
        FatalErrorInFunction()
            << "When the option 'modifiedPlaneStrain' is activated, the number "
            << "of slices cannot be less than 1," << nl
            << "as the slices are needed to perform the axial force balance." << nl
            << "Check that a sliceMapper different than \"none\" is used "
            << "or check the slice definition."
            << abort(FatalError);
    }

    if (!springForce_.valid())
    {
#ifdef OPENFOAMFOUNDATION
        springForce_.set(new scalarField(nSlices, 0.0));
#elif OPENFOAMESI
        springForce_.reset(new scalarField(nSlices, 0.0));
#endif
    }

    if (!pressureForce_.valid())
    {
#ifdef OPENFOAMFOUNDATION
        pressureForce_.set(new scalarField(nSlices, 0.0));
#elif OPENFOAMESI
        pressureForce_.reset(new scalarField(nSlices, 0.0));
#endif
    }

    if (!frictionForce_.valid())
    {
#ifdef OPENFOAMFOUNDATION
        frictionForce_.set(new scalarField(nSlices, 0.0));
#elif OPENFOAMESI
        frictionForce_.reset(new scalarField(nSlices, 0.0));
#endif
    }

    if (!slip0_.valid())
    {
#ifdef OPENFOAMFOUNDATION
        slip0_.set(new scalarField(nSlices, 0.0));
#elif OPENFOAMESI
        slip0_.reset(new scalarField(nSlices, 0.0));
#endif
    }

    if (!slip_.valid())
    {
        IOobject slipIO
        (
            "frictionSlip",
            mesh_.time().timeName(),
            "uniform",
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        );

#ifdef OPENFOAMFOUNDATION
        slip_.set(new scalarIOList(slipIO));
#elif OPENFOAMESI
        slip_.reset(new scalarIOList(slipIO));
#endif

        if (slip_().size() != nSlices)
        {
            slip_().setSize(nSlices);
            slip_() = 0.0;
        }
    }

    // Start from the current axial strain (e.g. mapped from a previous run)
    if (!epsilonZRelax_.valid())
    {
        const volScalarField epsilonZInit
        (
            "epsilonZRelaxInit",
            epsilon.component(symmTensor::ZZ)
        );

#ifdef OPENFOAMFOUNDATION
        epsilonZRelax_.set(new scalarField(mapper_->sliceAverage(epsilonZInit)));
#elif OPENFOAMESI
        epsilonZRelax_.reset(new scalarField(mapper_->sliceAverage(epsilonZInit)));
#endif
    }
    
    // Update slip0_ once per time-step (used by friction iteration)
    const bool newTimeStep = (timeCheck_ != mesh_.time().timeIndex());

    if (newTimeStep)
    {
        slip0_() = slip_();
        timeCheck_ = mesh_.time().timeIndex();
    }

    // Material properties
    const volScalarField& mu = mat_.mu();
    const volScalarField& lambda = mat_.lambda();

    // Prepare 2*mu + lambda
    volScalarField twoMuLambda("twoMuLambda", 2*mu + lambda);  
    
    // Additional strains defined by constitutive mechanical laws
    const volSymmTensorField lawsAdditionalStrain(getLawsAdditionalStrain());

    // lambda*(epsElX+epsElY)
    volScalarField lambdaEpsElXEpsElY
    (
        "lambdaEpsElXEpsElY",
        lambda*
        (
            epsilon.component(symmTensor::XX)
          + epsilon.component(symmTensor::YY)
          - additionalStrain_.component(symmTensor::XX)
          - additionalStrain_.component(symmTensor::YY)
          - lawsAdditionalStrain.component(symmTensor::XX)
          - lawsAdditionalStrain.component(symmTensor::YY)
        )
    );

    // (2mu+lambda)*epsAddZ
    volScalarField twoMuLambdaEpsAddZ
    (
        "twoMuLambdaEpsAddZ",
        twoMuLambda*
        (
            additionalStrain_.component(symmTensor::ZZ)
          + lawsAdditionalStrain.component(symmTensor::ZZ)
        )
    );

    // Add thermal expansion contribution
    if (thermalExpansion_)
    {
        twoMuLambdaEpsAddZ += twoMuLambda*epsTh_.component(symmTensor::ZZ);

        lambdaEpsElXEpsElY -= lambda*
        (
            epsTh_.component(symmTensor::XX)
          + epsTh_.component(symmTensor::YY)
        );
    }

    // Old time epsZ (for incremental solvers)
    volScalarField epsilonOldZ
    (
        "epsilonOldZ",
        epsilon.oldTime().component(symmTensor::ZZ)
    );

    // Damage fields
    if (mesh_.foundObject<volTensorField>("damageTensor"))
    {
        const volScalarField damage =
            mesh_.lookupObject<volTensorField>("damageTensor").component(tensor::ZZ);

        twoMuLambda *= (1 - damage);
        lambdaEpsElXEpsElY *= (1 - damage);
        twoMuLambdaEpsAddZ *= (1 - damage);
    }
    else if (mesh_.foundObject<volScalarField>("damage"))
    {
        const volScalarField& damage =
            mesh_.lookupObject<volScalarField>("damage");

        twoMuLambda *= (1 - damage);
        lambdaEpsElXEpsElY *= (1 - damage);
        twoMuLambdaEpsAddZ *= (1 - damage);
    }  

    // Convert 3D fields to slice-average
    const scalarField& twoMuLambda_1D(mapper_->sliceAverage(twoMuLambda));
    const scalarField& lambdaEpsElXEpsElY_1D(mapper_->sliceAverage(lambdaEpsElXEpsElY));
    const scalarField& twoMuLambdaEpsAddZ_1D(mapper_->sliceAverage(twoMuLambdaEpsAddZ));
    const scalarField& epsilonOldZ_1D(mapper_->sliceAverage(epsilonOldZ));

    // Mesh volumes
    const scalarField& V(mesh_.V());

    // Slice type + volumes
    labelList isFuel(nSlices, 0);
    scalarField volumePerSlice(nSlices, 0.0);

    const PtrList<labelList>& sliceAddrList(mapper_->sliceAddrList());

    forAll(sliceAddrList, sliceID)
    {
        const labelList& addr(sliceAddrList[sliceID]);

        isFuel[sliceID] = mapper_->isFuel()[sliceID];

        scalarField Vaddr(V, addr);
        volumePerSlice[sliceID] = gSum(Vaddr);
    }

   // Slice heights (computed from points)
   scalarField sliceHeights(nSlices, 0.0);
   scalarField sliceZMid(nSlices, 0.0);

   const vectorField& points = mesh_.points();
   const labelListList& cellPoints = mesh_.cellPoints();

   const scalarField z = (points & pinDirection);
   const scalarField r = mag(points - (z*pinDirection));

   scalar fuelTopMaxR(0);
   scalar fuelTopMinR(0);
   scalar cladTopMaxR(0);
   scalar cladTopMinR(0);

   forAll(sliceAddrList, sliceID)
   {
       const labelList& addr(sliceAddrList[sliceID]);

       scalar zMax = -GREAT;
       scalar zMin =  GREAT;

       scalar rMax = -GREAT;
       scalar rMin =  GREAT;

       forAll(addr, addrI)
       {
           const label cellI = addr[addrI];
           const labelList& ptIds = cellPoints[cellI];

           forAll(ptIds, i)
           {
               const label ptI = ptIds[i];
               zMin = min(zMin, z[ptI]);
               zMax = max(zMax, z[ptI]);

               rMax = max(rMax, r[ptI]);
               rMin = min(rMin, r[ptI]);
           }
       }

       reduce(zMin, minOp<scalar>());
       reduce(zMax, maxOp<scalar>());

       reduce(rMin, minOp<scalar>());
       reduce(rMax, maxOp<scalar>());

       if (isFuel[sliceID])
       {
           fuelTopMaxR = rMax;
           fuelTopMinR = rMin;
       }
       else
       {
           cladTopMaxR = rMax;
           cladTopMinR = rMin;
       }

       sliceHeights[sliceID] = zMax - zMin;
       sliceZMid[sliceID] = 0.5*(zMax + zMin);
   }

    // Tied friction: pair each fuel slice with the clad slice at the same
    // mid-height (clad-only slices, e.g. the plenum, stay unpaired)
    labelList matchedCladSlice(nSlices, -1);
    boolList cladPaired(nSlices, false);

    if (frictionModel_ == "tied")
    {
        forAll(sliceAddrList, sliceID)
        {
            if (!isFuel[sliceID]) continue;

            const scalar tol = 0.05*max(sliceHeights[sliceID], SMALL);

            scalar bestDist(GREAT);
            label best(-1);

            forAll(sliceAddrList, sliceJ)
            {
                if (isFuel[sliceJ]) continue;

                const scalar dist = mag(sliceZMid[sliceJ] - sliceZMid[sliceID]);

                if (dist < bestDist)
                {
                    bestDist = dist;
                    best = sliceJ;
                }
            }

            if (best >= 0 && bestDist < tol)
            {
                matchedCladSlice[sliceID] = best;
                cladPaired[best] = true;
            }
            else
            {
                FatalErrorInFunction
                    << "frictionModel tied needs a clad slice at the height "
                    << "of each fuel slice; none found for fuel slice "
                    << sliceID << " (z = " << sliceZMid[sliceID] << " m)."
                    << abort(FatalError);
            }
        }
    }

    // Fuel and clad slices from top to bottom: the friction force carried
    // by a slice is accumulated from the top of its column
    labelList fuelTopDown;
    labelList cladTopDown;
    {
        DynamicList<label> fuelIDs;
        DynamicList<scalar> fuelZ;
        DynamicList<label> cladIDs;
        DynamicList<scalar> cladZ;

        forAll(sliceAddrList, sliceID)
        {
            if (isFuel[sliceID])
            {
                fuelIDs.append(sliceID);
                fuelZ.append(-sliceZMid[sliceID]);
            }
            else
            {
                cladIDs.append(sliceID);
                cladZ.append(-sliceZMid[sliceID]);
            }
        }

        fuelTopDown = labelList(fuelIDs, sortedOrder(fuelZ));
        cladTopDown = labelList(cladIDs, sortedOrder(cladZ));
    }

    // ---------------------------------------------------------------------
    // Friction prep (gap width, interface pressure, mu, area, old displacements)
    //
    // We cannot just slice-average: we need consistency between opposite sides
    // (fuel/clad) across the coupled interface. Hence AMI mapping on the patch.
    // ---------------------------------------------------------------------
    scalarField gapWidth_1D(nSlices, 0.0);
    scalarField muOwn_1D(nSlices, 0.0);
    scalarField muNbr_1D(nSlices, 0.0);
    scalarField interfacePressure_1D(nSlices, 0.0);
    scalarField contactForce_1D(nSlices, 0.0);
    scalarField magSf_1D(nSlices, 0.0);
    scalarField dispOldOwn_1D(nSlices, 0.0);
    scalarField dispOldNbr_1D(nSlices, 0.0);

    // Will be recomputed inside the force iteration (depends on current D)
    scalarField dispOwn_1D(nSlices, 0.0);
    scalarField dispNbr_1D(nSlices, 0.0);

    // Fields used for friction mapping
    const volScalarField& gapWidth = mesh_.lookupObject<volScalarField>("gapWidth");
    const volScalarField& interfacePressure = mesh_.lookupObject<volScalarField>("interfaceP");
    const volVectorField& dispOld = mesh_.lookupObject<volVectorField>("D").oldTime();
    const surfaceScalarField& magSf = mesh_.magSf();

    // Interpolate neighbour fields once per coupled patch instead of once
    // per face (AMI interpolation is also collective in parallel)
    const fvBoundaryMesh& bMesh = mesh_.boundary();

    PtrList<scalarField> muNbrPatches(bMesh.size());
    PtrList<vectorField> dispOldNbrPatches(bMesh.size());

    forAll(bMesh, patchID)
    {
        if (isType<regionCoupledOFFBEATFvPatch>(bMesh[patchID]))
        {
            const regionCoupledOFFBEATFvPatch& rcp =
                refCast<const regionCoupledOFFBEATFvPatch>(bMesh[patchID]);

            const label nbrPatchID = rcp.nbrPatchID();

            muNbrPatches.set
            (
                patchID,
                rcp.regionCoupledPatch().interpolate
                (
                    mu.boundaryField()[nbrPatchID]
                ).ptr()
            );

            dispOldNbrPatches.set
            (
                patchID,
                rcp.regionCoupledPatch().interpolate
                (
                    dispOld.boundaryField()[nbrPatchID]
                ).ptr()
            );
        }
    }

    forAll(sliceAddrList, sliceID)
    {
        const labelList& sliceAddr = sliceAddrList[sliceID];
        const List<cell> sliceCells(mesh_.cells(), sliceAddr);

        forAll(sliceCells, j)
        {
            const cell& c = sliceCells[j];

            forAll(c, faceI)
            {
                const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);
                if (patchID < 0) continue;

                if (!isType<regionCoupledOFFBEATFvPatch>(mesh_.boundary()[patchID]))
                {
                    continue;
                }

                const scalarField& gapWidthP = gapWidth.boundaryField()[patchID];
                const scalarField& interfacePressureP = interfacePressure.boundaryField()[patchID];
                const scalarField& muOwnP = mu.boundaryField()[patchID];
                const scalarField& muNbrP = muNbrPatches[patchID];

                const vectorField& dispOldP = dispOld.boundaryField()[patchID];
                const vectorField& dispOldNbrP = dispOldNbrPatches[patchID];

                const scalarField& magSfP = magSf.boundaryField()[patchID];

                const label faceID = mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);
                if (faceID < 0) continue;

                // Contact / overlap convention: gapWidth < 0 => in contact
                if (gapWidthP[faceID] < 0.0)
                {
                    const scalar w = magSfP[faceID];

                    gapWidth_1D[sliceID]         += gapWidthP[faceID]*w;
                    interfacePressure_1D[sliceID] += interfacePressureP[faceID]*w;
                    contactForce_1D[sliceID]      += mag(interfacePressureP[faceID])*w;

                    muOwn_1D[sliceID]            += muOwnP[faceID]*w;
                    muNbr_1D[sliceID]            += muNbrP[faceID]*w;

                    dispOldOwn_1D[sliceID]       += (dispOldP[faceID] & pinDirection)*w;
                    dispOldNbr_1D[sliceID]       += (dispOldNbrP[faceID] & pinDirection)*w;

                    magSf_1D[sliceID]            += w;
                }
            }
        }
    }

    reduce(gapWidth_1D, sumOp<scalarField>());
    reduce(interfacePressure_1D, sumOp<scalarField>());
    reduce(contactForce_1D, sumOp<scalarField>());
    reduce(muOwn_1D, sumOp<scalarField>());
    reduce(muNbr_1D, sumOp<scalarField>());
    reduce(dispOldOwn_1D, sumOp<scalarField>());
    reduce(dispOldNbr_1D, sumOp<scalarField>());
    reduce(magSf_1D, sumOp<scalarField>());

    forAll(magSf_1D, sliceID)
    {
        const scalar denom = max(magSf_1D[sliceID], SMALL);
        gapWidth_1D[sliceID]         /= denom;
        interfacePressure_1D[sliceID] /= denom;
        muOwn_1D[sliceID]            /= denom;
        muNbr_1D[sliceID]            /= denom;
        dispOldOwn_1D[sliceID]       /= denom;
        dispOldNbr_1D[sliceID]       /= denom;
    }

    // =========================================================
    // Spring/pressure/friction iteration (axial force balance)
    // =========================================================
    scalar forceAverage(0);
    scalar forceAveragePrev(GREAT);

    scalarField epsilonZ_1D(nSlices, 0.0);

    label iterSpring(0);

    // Tied stick value per fuel slice (debug output)
    scalarField frictionTStick_1D(nSlices, 0.0);

    // Coulomb capacity per fuel slice: mu*contact force, summed over the
    // faces in contact only and scaled to the full rod
    scalarField capacity_1D(nSlices, 0.0);

    if (frictionModel_ == "tied")
    {
        if (newTimeStep)
        {
            capacityRelax_.reset();
            stickRelax_.reset();
        }

        scalar forceScale(SMALL);

        forAll(fuelTopDown, i)
        {
            const label f = fuelTopDown[i];

            capacity_1D[f] =
                mag(frictionCoeff_)*contactForce_1D[f]/angularFraction;

            forceScale = max(forceScale, mag(frictionForce_()[f]));
            forceScale = max(forceScale, capacity_1D[f]);
        }

        // A slice whose contact closes and opens from call to call can make
        // the friction force jump back and forth (the axial force changes its
        // radius through the Poisson effect): its capacity is relaxed
        capacity_1D = capacityRelax_.relax(capacity_1D);

        capacityResidual_ = capacityRelax_.residual()/forceScale;
    }

    // Tied friction between each fuel slice centre and the one above (debug
    // output)
    scalarField frictionSlice_1D(nSlices, 0.0);

    // Change of the friction force profile by its relaxation in the first
    // pass of this call, kept in the later passes of the spring loop
    scalarField stickOffset(fuelTopDown.size(), 0.0);

    do
    {
        // Save previous forces for relaxation
        const scalarField frictionForcePrev(frictionForce_());
        const scalarField springForcePrev(springForce_());
        const scalarField pressureForcePrev(pressureForce_());

        forceAveragePrev =
            gSum(mag(springForce_() + pressureForce_() + frictionForce_())*volumePerSlice)
          / gSum(volumePerSlice);

        // Slice-dependent axial strain
        if (frictionModel_ == "tied")
        {
            // T = axial force moved by friction from the fuel to the clad
            // above the centre of each fuel slice. The stick value of a pair
            // gives fuel and clad the same axial strain increment since the
            // last time step; summing their balances removes friction and
            // spring (action-reaction pairs), leaving one equation for the
            // shared increment. T may change between neighbouring slice
            // centres by at most the Coulomb capacity of the contact between
            // them (half of the capacity of each slice lies on either side of
            // its centre). Coulomb friction for the whole stack: where the
            // change is below the capacity the fuel does not move along the
            // clad, where it is at the capacity friction acts against the
            // movement; the fuel movement at a height sums the strain
            // mismatch of all slices below it (the stack stands on the bottom
            // plug), so all slices are solved together
            scalarField frictionT(nSlices, 0.0);

            // Per fuel slice from the top: stick value, weight of the
            // mismatch (height times fuel-clad mismatch per newton), capacity
            // to the centre above and upper bound of T
            const label nFuel = fuelTopDown.size();
            scalarField stickTopDown(nFuel, 0.0);
            scalarField weightTopDown(nFuel, 0.0);
            scalarField dTMaxTopDown(nFuel, 0.0);
            scalarField TMaxTopDown(nFuel, GREAT);

            scalar capacityAbove(0);

            forAll(fuelTopDown, i)
            {
                const label f = fuelTopDown[i];
                const label c = matchedCladSlice[f];

                const scalar sliceA_f =
                    volumePerSlice[f]/(angularFraction*sliceHeights[f]);
                const scalar sliceA_c =
                    volumePerSlice[c]/(angularFraction*sliceHeights[c]);

                const scalar combo_f =
                    twoMuLambdaEpsAddZ_1D[f] - lambdaEpsElXEpsElY_1D[f];
                const scalar combo_c =
                    twoMuLambdaEpsAddZ_1D[c] - lambdaEpsElXEpsElY_1D[c];

                // Shared strain increment of the stuck pair
                const scalar denom =
                    sliceA_f*twoMuLambda_1D[f] + sliceA_c*twoMuLambda_1D[c];

                const scalar delta =
                (
                    pressureForce_()[f] + pressureForce_()[c]
                  - sliceA_f*(epsilonOldZ_1D[f]*twoMuLambda_1D[f] - combo_f)
                  - sliceA_c*(epsilonOldZ_1D[c]*twoMuLambda_1D[c] - combo_c)
                )/max(denom, SMALL);

                const scalar frictionTStick =
                    sliceA_f*((epsilonOldZ_1D[f] + delta)*twoMuLambda_1D[f] - combo_f)
                  - springForce_()[f] - pressureForce_()[f];

                const scalar capacity = capacity_1D[f];

                stickTopDown[i] = frictionTStick;

                weightTopDown[i] =
                    sliceHeights[f]
                   *(
                        1/max(sliceA_f*twoMuLambda_1D[f], SMALL)
                      + 1/max(sliceA_c*twoMuLambda_1D[c], SMALL)
                    );

                dTMaxTopDown[i] = 0.5*(capacityAbove + capacity);

                // Stacked pellets carry no tension: friction may pull the
                // fuel column only until it cancels the spring and gas load
                TMaxTopDown[i] = -(springForce_()[f] + pressureForce_()[f]);

                frictionTStick_1D[f] = frictionTStick;

                capacityAbove = capacity;
            }

            scalarField TTopDown
            (
                coulombFrictionForce
                (
                    stickTopDown,
                    weightTopDown,
                    dTMaxTopDown,
                    TMaxTopDown,
                    !fuelColumnTension_
                )
            );

            // Relax a force profile that swings between calls (once per call)
            if (stickRelaxation_)
            {
                if (iterSpring == 0)
                {
                    const scalarField TRelaxed(stickRelax_.relax(TTopDown));
                    stickOffset = TRelaxed - TTopDown;

                    scalar forceScale(SMALL);
                    forAll(TTopDown, i)
                    {
                        forceScale = max(forceScale, mag(TTopDown[i]));
                        forceScale = max(forceScale, dTMaxTopDown[i]);
                    }

                    capacityResidual_ =
                        max
                        (
                            capacityResidual_,
                            stickRelax_.residual()/forceScale
                        );
                }

                TTopDown += stickOffset;
            }

            // T at the centre of the slice above
            scalar frictionTAbove(0);

            forAll(fuelTopDown, i)
            {
                const label f = fuelTopDown[i];

                frictionT[f] = TTopDown[i];
                frictionT[matchedCladSlice[f]] = -TTopDown[i];

                frictionSlice_1D[f] = TTopDown[i] - frictionTAbove;

                frictionTAbove = TTopDown[i];
            }

            // Clad below the stack carries all the friction of the stack
            if (fuelTopDown.size())
            {
                const scalar zStackBottom = sliceZMid[fuelTopDown.last()];

                forAll(cladTopDown, i)
                {
                    const label c = cladTopDown[i];

                    if (!cladPaired[c] && sliceZMid[c] < zStackBottom)
                    {
                        frictionT[c] = -frictionTAbove;
                    }
                }
            }

            forAll(sliceAddrList, sliceID)
            {
                const scalar sliceA =
                    volumePerSlice[sliceID]/(angularFraction*sliceHeights[sliceID]);

                const scalar combo =
                    twoMuLambdaEpsAddZ_1D[sliceID] - lambdaEpsElXEpsElY_1D[sliceID];

                const scalar epsCandidate =
                (
                    (
                        springForce_()[sliceID]
                      + pressureForce_()[sliceID]
                      + frictionT[sliceID]
                    )/sliceA
                  + combo
                )/max(twoMuLambda_1D[sliceID], SMALL);

                // Relax against the previous iteration: the stick value
                // couples fuel and clad strain directly
                epsilonZ_1D[sliceID] =
                    relax_*epsCandidate + (1 - relax_)*epsilonZRelax_()[sliceID];

                epsilonZRelax_()[sliceID] = epsilonZ_1D[sliceID];

                // Friction force carried by the relaxed strain
                frictionForce_()[sliceID] =
                    sliceA*(epsilonZ_1D[sliceID]*twoMuLambda_1D[sliceID] - combo)
                  - springForce_()[sliceID] - pressureForce_()[sliceID];
            }
        }
        else
        {
            forAll(springForce_(), sliceID)
            {
                const scalar sliceA =
                    volumePerSlice[sliceID]/(angularFraction*sliceHeights[sliceID]);

                epsilonZ_1D[sliceID] =
                (
                    springForce_()[sliceID]/sliceA
                  + pressureForce_()[sliceID]/sliceA
                  + frictionForce_()[sliceID]/sliceA
                  - lambdaEpsElXEpsElY_1D[sliceID]
                  + twoMuLambdaEpsAddZ_1D[sliceID]
                )/(max(twoMuLambda_1D[sliceID], SMALL));
            }
        }

        // Redistribute axial strain to cells (and patch faces)
        scalar totalAxialDispFuel(0);
        scalar totalAxialDispClad(0);
        scalar totalAxialDispFuelOld(0);
        scalar totalAxialDispCladOld(0);

        forAll(sliceAddrList, sliceID)
        {
            const labelList& addr(sliceAddrList[sliceID]);

            scalar totalAxialDisp(0);
            scalar totalAxialDispOld(0);

            if (isFuel[sliceID])
            {
                totalAxialDispFuel += epsilonZ_1D[sliceID]*sliceHeights[sliceID];
                totalAxialDispFuelOld += epsilonOldZ_1D[sliceID]*sliceHeights[sliceID];

                totalAxialDisp = totalAxialDispFuel;
                totalAxialDispOld = totalAxialDispFuelOld;
            }
            else
            {
                totalAxialDispClad += epsilonZ_1D[sliceID]*sliceHeights[sliceID];
                totalAxialDispCladOld += epsilonOldZ_1D[sliceID]*sliceHeights[sliceID];

                totalAxialDisp = totalAxialDispClad;
                totalAxialDispOld = totalAxialDispCladOld;
            }

            forAll(addr, addrI)
            {
                const label cellI = addr[addrI];

                epsilon[cellI].zz() = epsilonZ_1D[sliceID];

                if (mesh_.foundObject<fvMesh>("referenceMesh"))
                {
                    D[cellI].z() = totalAxialDisp - totalAxialDispOld;
                }
                else
                {
                    D[cellI].z() = totalAxialDisp;
                }

                // Correct z-component on boundary faces using cell value.
                // (Cannot use correctBoundaryConditions: would alter x/y components.)
                const cell& c = mesh_.cells()[cellI];

                forAll(c, faceI)
                {
                    const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);
                    if (patchID < 0) continue;

                    const label faceID = mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);
                    if (faceID < 0) continue;

                    if
                    (
                        !isType<emptyFvPatchSymmTensorField>(epsilon.boundaryField()[patchID])
                    )
                    {
                        epsilon.boundaryFieldRef()[patchID][faceID].zz() =
                            epsilon[cellI].zz();

                        D.boundaryFieldRef()[patchID][faceID].z() =
                            D[cellI].z();
                    }
                }
            }
        }

        // Penalty friction from the relative axial slip of each slice
        if (frictionModel_ == "penalty")
        {
            // Build AMI-consistent own/nbr axial displacement for friction
            dispOwn_1D = 0.0;
            dispNbr_1D = 0.0;

            // Interpolate neighbour displacement once per coupled patch
            PtrList<vectorField> dispNbrPatches(bMesh.size());

            forAll(bMesh, patchID)
            {
                if (isType<regionCoupledOFFBEATFvPatch>(bMesh[patchID]))
                {
                    const regionCoupledOFFBEATFvPatch& rcp =
                        refCast<const regionCoupledOFFBEATFvPatch>(bMesh[patchID]);

                    dispNbrPatches.set
                    (
                        patchID,
                        rcp.regionCoupledPatch().interpolate
                        (
                            D.boundaryField()[rcp.nbrPatchID()]
                        ).ptr()
                    );
                }
            }

            forAll(sliceAddrList, sliceID)
            {
                const labelList& sliceAddr = sliceAddrList[sliceID];
                const List<cell> sliceCells(mesh_.cells(), sliceAddr);

                forAll(sliceCells, j)
                {
                    const cell& c = sliceCells[j];

                    forAll(c, faceI)
                    {
                        const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);
                        if (patchID < 0) continue;

                        if (!isType<regionCoupledOFFBEATFvPatch>(mesh_.boundary()[patchID]))
                        {
                            continue;
                        }

                        const vectorField& dispOwnP = D.boundaryField()[patchID];
                        const vectorField& dispNbrP = dispNbrPatches[patchID];

                        const scalarField& gapWidthP = gapWidth.boundaryField()[patchID];
                        const scalarField& magSfP = magSf.boundaryField()[patchID];

                        const label faceID = mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);
                        if (faceID < 0) continue;

                        if (gapWidthP[faceID] < 0.0)
                        {
                            const scalar w = magSfP[faceID];

                            dispOwn_1D[sliceID] += (dispOwnP[faceID] & pinDirection)*w;
                            dispNbr_1D[sliceID] += (dispNbrP[faceID] & pinDirection)*w;
                        }
                    }
                }
            }

            reduce(dispOwn_1D, sumOp<scalarField>());
            reduce(dispNbr_1D, sumOp<scalarField>());

            forAll(magSf_1D, sliceID)
            {
                const scalar denom = max(magSf_1D[sliceID], SMALL);
                dispOwn_1D[sliceID] /= denom;
                dispNbr_1D[sliceID] /= denom;
            }

            // Compute axial friction force per slice (penalty + Coulomb cap)
            forAll(sliceAddrList, sliceID)
            {
                if (gapWidth_1D[sliceID] < 0.0)
                {
                    const scalar sliceA = 2*pi*fuelTopMaxR*sliceHeights[sliceID];

                    const scalar muEff = min(muOwn_1D[sliceID], muNbr_1D[sliceID]);

                    const scalar stiffness =
                        penaltyScaleFactFriction_*muEff;

                    const scalar frictionMax =
                        frictionCoeff_*interfacePressure_1D[sliceID];

                    // Relative axial slip increment (own - nbr), accumulated over time-step
                    slip_()[sliceID] =
                        slip0_()[sliceID]
                      + (dispOwn_1D[sliceID] - dispOldOwn_1D[sliceID])
                      - (dispNbr_1D[sliceID] - dispOldNbr_1D[sliceID]);

                    const scalar frictionTrial = stiffness*slip_()[sliceID] / sliceHeights[sliceID];

                    // Optional scaling for the fitting/transition (kept as you intended)
                    const scalar fittingPenaltyCoeff =
                        min
                        (
                            scalar(1.0),
                            mag(interfacePressure_1D[sliceID]/frictionSaturationPressure_)
                        );

                    const scalar frictionCapped =
                        min(mag(frictionMax), mag(frictionTrial)*fittingPenaltyCoeff);

                    // Return mapping: when sliding, keep only the elastic part of the
                    // slip, so that the force can reverse as soon as the relative
                    // motion does
                    if (mag(frictionTrial)*fittingPenaltyCoeff > mag(frictionMax))
                    {
                        slip_()[sliceID] *=
                            mag(frictionMax)/(mag(frictionTrial)*fittingPenaltyCoeff);
                    }

                    const scalar sgn = -frictionTrial/(mag(frictionTrial) + SMALL);

                    frictionForce_()[sliceID] = sgn*frictionCapped*sliceA;
                }
                else
                {
                    frictionForce_()[sliceID] = 0.0;
                    slip_()[sliceID] = 0.0;
                }
            }

            // Accumulate from the top of each column: a slice carries the
            // friction of all slices above it and half of its own
            for (label columnI = 0; columnI < 2; columnI++)
            {
                const labelList& order =
                    (columnI == 0 ? fuelTopDown : cladTopDown);

                scalar frictionAbove(0);

                forAll(order, i)
                {
                    const label sliceID = order[i];
                    const scalar frictionLocal = frictionForce_()[sliceID];

                    frictionForce_()[sliceID] = frictionAbove + 0.5*frictionLocal;
                    frictionAbove += frictionLocal;
                }
            }
        }

        // Update spring and pressure force
        scalar pFluid(0);

#ifdef OPENFOAMESIORFOUNDATION
        if (fluidPressureList_.valid())
        {
            pFluid = fluidPressureList_->value
            (
                mesh_.time().timeToUserTime(mesh_.time().value())
            );
        }
#endif

        // Total spring elongation (fuel relative to clad)
        const scalar springDisp =
            max(totalAxialDispFuel - totalAxialDispClad + springPreCompression_, 0.0);

        forAll(sliceAddrList, sliceID)
        {
            if (pressureOnSliceArea_)
            {
                // Gap gas pressure on the actual slice cross-section
                // (no fuel/cladding or cylindrical assumptions; coolant
                // pressure is not used in this mode)
                springForce_()[sliceID] =
                    isFuel[sliceID]
                  ? -springModulus_*springDisp
                  :  springModulus_*springDisp;

                const scalar sliceA =
                    volumePerSlice[sliceID]/(angularFraction*sliceHeights[sliceID]);

                pressureForce_()[sliceID] = -gapGas.p()*sliceA;
            }
            else if (isFuel[sliceID])
            {
                springForce_()[sliceID] = -springModulus_*springDisp;

                const scalar rMax = fuelTopMaxR;
                const scalar rMin = fuelTopMinR;

                pressureForce_()[sliceID] =
                    -gapGas.p()*pi*(pow(rMax, 2.0) - pow(rMin, 2.0));
            }
            else
            {
                springForce_()[sliceID] = springModulus_*springDisp;

                const scalar rMax = cladTopMaxR;
                const scalar rMin = cladTopMinR;

                pressureForce_()[sliceID] =
                    gapGas.p()*pi*(pow(rMin, 2.0)) - pFluid*pi*(pow(rMax, 2.0));
            }
        }

        // Relax forces (the tied friction force follows the relaxed strain)
        if (frictionModel_ == "penalty")
        {
            frictionForce_() =
                frictionForce_()*relax_ + frictionForcePrev*(1 - relax_);
        }

        springForce_() =
            springForce_()*relax_ + springForcePrev*(1 - relax_);

        pressureForce_() =
            pressureForce_()*relax_ + pressureForcePrev*(1 - relax_);

        forceAverage =
            gSum(mag(springForce_() + pressureForce_() + frictionForce_())*volumePerSlice)
          / gSum(volumePerSlice);
    }
    while
    (
        mag(forceAveragePrev - forceAverage)
      > precision_*mag(forceAveragePrev)
     && ++iterSpring < maxIterSpring_
    );

    if (iterSpring >= maxIterSpring_)
    {
        WarningInFunction
            << "Axial force balance not converged after " << maxIterSpring_
            << " iterations (relative change "
            << mag(forceAveragePrev - forceAverage)/max(mag(forceAveragePrev), SMALL)
            << ")" << endl;
    }

    // Axial friction profile from the top of the stack
    if (debug)
    {
        Info<< "frictionProfile time " << mesh_.time().value()
            << " (z [m], fuel friction force [N], tied stick value [N], "
            << "slice capacity [N], gap width [m], contact pressure [Pa], "
            << "friction from the centre above [N], fuel and clad axial strain, "
            << "fuel and clad axial strain increment, "
            << "fuel axial force [N], > 0 = tension)" << nl;

        forAll(fuelTopDown, i)
        {
            const label f = fuelTopDown[i];
            const label c = matchedCladSlice[f];

            const scalar epsClad = (c >= 0) ? epsilonZ_1D[c] : 0;
            const scalar dEpsClad =
                (c >= 0) ? epsilonZ_1D[c] - epsilonOldZ_1D[c] : 0;

            Info<< "frictionProfile " << sliceZMid[f] << " "
                << frictionForce_()[f] << " " << frictionTStick_1D[f] << " "
                << capacity_1D[f] << " " << gapWidth_1D[f] << " "
                << interfacePressure_1D[f] << " " << frictionSlice_1D[f] << " "
                << epsilonZ_1D[f] << " " << epsClad << " "
                << epsilonZ_1D[f] - epsilonOldZ_1D[f] << " " << dEpsClad << " "
                << springForce_()[f] + pressureForce_()[f] + frictionForce_()[f]
                << nl;
        }
    }
}


Foam::scalar Foam::rheologyByMaterial::nextDeltaT()
{
    scalar deltaT(GREAT);

    const labelListList& matAddrList(mat_.matAddrList());

    forAll(mat_.materialsList(), i)
    {
        const labelList& addr(matAddrList[i]);
        deltaT = 
        min(deltaT, lawsList_[i].nextDeltaT(addr));
        deltaT =
        min(deltaT, mat_.materialsListRef()[i].damageNextDeltaT());
    }

    return deltaT;
}


Foam::scalar Foam::rheologyByMaterial::nextMacroTime()
{
    scalar macroTime(GREAT);

    forAll(mat_.materialsList(), i)
    {
        macroTime = 
        min(macroTime,lawsList_[i].nextMacroTime());
    }

    return macroTime;
} 


Foam::scalar Foam::rheologyByMaterial::lastMacroTime()
{
    scalar lastMacroTime(GREAT);

    forAll(mat_.materialsList(), i)
    {
        lastMacroTime =
        min(lastMacroTime, lawsList_[i].lastMacroTime());
    }

    return lastMacroTime;
}


bool Foam::rheologyByMaterial::converged()
{
    // Existing pressure-equation (sigmaHyd) check, unchanged.
    bool converged(rheology::converged());

    // Generic: ask each constitutive law whether IT considers itself
    // converged. rheologyByMaterial has no knowledge of what that means
    // for any given law (e.g. UO2Matpro reads its own "epsilonCreepEq"
    // tolerance from fvSolution internally) -- this just ANDs the
    // per-material answers together.
    forAll(mat_.materialsList(), i)
    {
        converged = converged and lawsList_[i].converged();
        converged = converged and mat_.materialsList()[i].damageConverged();
    }

    // Tied friction: a relaxed capacity must have settled
    if (frictionModel_ == "tied")
    {
        converged = converged and capacityResidual_ < frictionTolerance_;
    }

    return converged;
}

// ************************************************************************* //


