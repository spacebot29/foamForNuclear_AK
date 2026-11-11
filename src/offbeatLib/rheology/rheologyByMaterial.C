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
#include "volPointInterpolation.H"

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
    springModulus_(0),
    springPreCompression_(0),
    mapper_(nullptr),
    frictionCoeff_(0),
    penaltyScaleFactFriction_(0.001),
    frictionSaturationPressure_(1e6),
    timeCheck_(0),
    relax_(1.0),
    pressureOnSliceArea_(false),
    springForce_(),
    pressureForce_(),
    frictionForce_(),
    slip0_(),
    slip_()
{    
    lawsList_.clear();
    lawsList_.resize(mat_.materialsList().size());

    if(modifiedPlaneStrain_)
    {
        precision_ = 
        rheologyDict_.lookupOrDefault<scalar>("precisionSpring", 1e-6);

        springModulus_ = 
        rheologyDict_.lookupOrDefault<scalar>("springModulus", 3.5e3);  

        springPreCompression_ = 
        rheologyDict_.lookupOrDefault<scalar>("springPreCompression", 0.0);  

        frictionCoeff_ = 
        rheologyDict_.lookupOrDefault<scalar>("frictionCoefficient", 0.0); 

        penaltyScaleFactFriction_ = 
        rheologyDict_.lookupOrDefault<scalar>("penaltyFriction", 0.001);

        frictionSaturationPressure_ = 
        rheologyDict_.lookupOrDefault<scalar>("frictionSaturationPressure", 1e6);

        relax_ = 
        rheologyDict_.lookupOrDefault<scalar>("relax", 1.0);

        pressureOnSliceArea_ =
        rheologyDict_.lookupOrDefault<bool>("pressureOnSliceArea", false);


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
    //
    // Known limitations (open points):
    //
    // 1. Friction is not accumulated along the pin axis.
    //    The axial force of slice i must include the friction of all the
    //    slices between z_i and the top (free) end of the column:
    //      N(z_i) = F_spring + F_pressure(z_i)
    //             + sum_{j above i} F_friction,j + 0.5*F_friction,i
    //    Here only F_friction,i is used.
    //    If fuel and cladding stick (PCMI with frictionCoefficient > 0),
    //    then the axial load transfer is underestimated.
    //    The error grows with the distance of the slice from the top end.
    //
    // 2. The friction area uses fuelTopMaxR for every slice.
    //    fuelTopMaxR is the outer radius of the last fuel slice in the list.
    //    The contact area of each slice is already available in magSf_1D.
    //
    // 3. Each column (fuel, cladding) must be a single stack of slices.
    //    There must be one slice per height, ordered from bottom to top.
    //    Axial displacements are summed over all fuel slices and over all
    //    cladding slices, in list order.
    //    If two cell zones of the same column share the same heights
    //    (e.g. cladding substrate and liner), then they must be merged with
    //    the sliceMapper option mergeMaterials.
    //    If they are not merged, then the axial displacement and the end-cap
    //    force are counted twice. No check detects this case.
    //
    // 4. D.z() of every cell is the displacement of the top of its slice.
    //    The cell centre is at mid-height, so D.z() is offset by
    //    0.5*epsilonZ*h. This offset enters the slip used for friction.
    //
    // 5. If pressureOnSliceArea is true, then cladding slices get -p_gap*A.
    //    This is valid only if the slice is fully immersed in the gap gas.
    //    In a sealed rod the axial force in the cladding comes from the
    //    end caps:
    //      N_clad(z) = p_gap*pi*r_in(z)^2 - p_cool*pi*r_out(z)^2
    //    This approach neglects the contribution of the external pressure
    //    of the coolant. Therefore it must not be used to simulate a rod
    //    during reactor operation (p_cool ~ 155 bar).
    //    It also inverts the sign of the gap-pressure term in the cladding:
    //    the end cap puts the cladding in tension, not in compression.
    //    Therefore it must not be used for a sealed rod in dry storage
    //    either (p_cool ~ 1 bar, cladding in axial tension).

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
#ifdef OPENFOAMFOUNDATION
        slip_.set(new scalarField(nSlices, 0.0));
#elif OPENFOAMESI
        slip_.reset(new scalarField(nSlices, 0.0));
#endif
    }    
    
    // Update slip0_ once per time-step (used by friction iteration)
    if (timeCheck_ != mesh_.time().timeIndex())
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

    // Slice volumes in the current configuration.
    // sigma is the Cauchy stress (largeStrainTotLag solves for J*Finv & sigma),
    // so the axial force balance needs the current slice cross-section
    // V/(angularFraction*h), with h from the deformed points below.
    // If the mesh does not move (total Lagrangian), mesh_.V() is the reference
    // volume and must be scaled by J.
    // If the mesh moves (updated Lagrangian), mesh_.V() is already current.
    // If J is not registered (small-strain solvers), the reference volume is
    // used, as the small-strain assumption implies.
    scalarField V(mesh_.V());

    if
    (
        !mesh_.foundObject<fvMesh>("referenceMesh")
     && mesh_.foundObject<volScalarField>("J")
    )
    {
        const volScalarField& J = mesh_.lookupObject<volScalarField>("J");

        forAll(V, cellI)
        {
            V[cellI] *= J.internalField()[cellI];
        }
    }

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

   // Points in the current (deformed) configuration: mesh points + D.
   // If the mesh moves, D is the increment of the current step, so the sum
   // is still the current position.
   const volPointInterpolation& pointInterp = volPointInterpolation::New(mesh_);
   const pointVectorField pointD(pointInterp.interpolate(D));
   const vectorField points(mesh_.points() + pointD.primitiveField());
   const labelListList& cellPoints = mesh_.cellPoints();

   const scalarField z = (points & pinDirection);
   const scalarField r = mag(points - (z*pinDirection));

   // Outer radius of the top fuel slice (friction area)
   scalar fuelTopMaxR(0);

   // Min and max radius of each slice (pressure forces)
   scalarField sliceMaxR(nSlices, 0.0);
   scalarField sliceMinR(nSlices, 0.0);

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
       }

       sliceMaxR[sliceID] = rMax;
       sliceMinR[sliceID] = rMin;

       sliceHeights[sliceID] = zMax - zMin;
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

                const scalar sgn = -frictionTrial/(mag(frictionTrial) + SMALL);

                frictionForce_()[sliceID] = sgn*frictionCapped*sliceA;
            }
            else
            {
                frictionForce_()[sliceID] = 0.0;
                slip_()[sliceID] = 0.0;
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
                // Not valid for the cladding of a sealed rod: see
                // "Known limitations" (5) at the top of this function.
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

                // Radii of this slice
                const scalar rMax = sliceMaxR[sliceID];
                const scalar rMin = sliceMinR[sliceID];

                pressureForce_()[sliceID] =
                    -gapGas.p()*pi*(pow(rMax, 2.0) - pow(rMin, 2.0));
            }
            else
            {
                springForce_()[sliceID] = springModulus_*springDisp;

                // Radii of this slice
                const scalar rMax = sliceMaxR[sliceID];
                const scalar rMin = sliceMinR[sliceID];

                pressureForce_()[sliceID] =
                    gapGas.p()*pi*(pow(rMin, 2.0)) - pFluid*pi*(pow(rMax, 2.0));
            }
        }

        // Relax forces (kept your relax_ usage as-is)
        frictionForce_() =
            frictionForce_()*relax_ + frictionForcePrev*(1 - relax_);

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
    );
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

    return converged;
}

// ************************************************************************* //


