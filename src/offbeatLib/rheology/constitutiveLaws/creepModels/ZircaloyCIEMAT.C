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

#include "tractionDisplacementFvPatchVectorField.H"
#include "ZircaloyCIEMAT.H"
#include "addToRunTimeSelectionTable.H"
#include "globalFieldLists.H"

#include "wedgePolyPatch.H" // Included to perform the check on the geometry

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(ZircaloyCIEMAT, 0);
    addToRunTimeSelectionTable
    (
        creepModel, 
        ZircaloyCIEMAT, 
        dictionary
    );
}

// * * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * //


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

namespace
{
    //- Reset one cell/face to "no creep this step": zero increments,
    //  accumulated strain frozen at the previous time step's value.
    //  MUST be called at every applicability-check rejection, because the
    //  increments are only zeroed once per time step: without this, a cell
    //  rejected on outer iteration >= 2 keeps a stale increment from an
    //  earlier outer iteration; rejected cells are still creeping.
    template<class ScalarArr, class SymmTensorArr, class ConstSymmTensorArr>
    inline void rejectCreep
    (
        const Foam::label i,
        ScalarArr& DepsTheta,
        SymmTensorArr& Deps,
        SymmTensorArr& eps,
        const ConstSymmTensorArr& epsOld
    )
    {
        DepsTheta[i] = 0.0;
        Deps[i]  = Foam::symmTensor::zero;
        eps[i]   = epsOld[i];
    }
}
// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::ZircaloyCIEMAT::ZircaloyCIEMAT
(
    const fvMesh& mesh,
    const dictionary& lawDict
)
:
    creepModel(mesh, lawDict),

    // Acquire the global options for dry storage settings, initialize the radii and the outer Pressure
    globalOpt_(mesh.lookupObject<globalOptions>("globalOptions")),
    timeStartDryStorage_(readScalar(globalOpt_.dryStorageDict().lookup("timeStartDryStorage"))),
    innerRadius_(patchRadius(thinWallPatchName("geometry", "innerPatch"))),
    outerRadius_(patchRadius(thinWallPatchName("geometry", "outerPatch"))),

    // Acquire the cut-off parameters used to verify the applicability of the model 
    shearTolerance_(lawDict.lookupOrDefault<scalar>("shearTolerance", 0.05)),
    hoopTolerance_(lawDict.lookupOrDefault<scalar>("hoopTolerance", 0.9)),

    // In the CIEMAT model, only the fluence is considered to account for irradiation hardening
    // Since we are in dry storage no other flux is assumed
    fastFluenceName_(lawDict.lookupOrDefault<word>("fastFluenceName", "fastFluence" )),
    fastFluence_(nullptr),

    // Increment of the azimuthal component of creep calculated with the CIEMAT correlation
    DepsilonCreepTheta_(createOrLookup<scalar>(mesh, "DepsilonCreepTheta")),

    // Considering a generic creep tensor, no other components needed
    DepsilonCreep_(createOrLookup<symmTensor>(mesh, "DepsilonCreep")),
    epsilonCreep_(createOrLookup<symmTensor>(mesh, "epsilonCreep")),


    timeIndex_(0),
    relax_(lawDict.lookupOrDefault<scalar>("relax", 1.0 )),

    cladIrradiation_("Irradiated"),

    // Default values for the irradiated sample
    A(300.0),
    B(2.95),
    C(1.5e4),
    D(2.8e-22)

{
    // -------------------------------------------------------------------------------------------

    // Check that the provided dry-storage start time is not larger than the simulation start time
    if (timeStartDryStorage_ > mesh_.time().value())
    {
        FatalErrorInFunction
        << nl
        << "Invalid dry-storage start time." << nl
        << "The dry-storage start time (" << timeStartDryStorage_ << " s) "
        << "is larger than the current simulation time (" << mesh_.time().value() << " s)." << nl
        << "ZircaloyCIEMAT can only be applied after the beginning of dry storage." << nl
        << abort(FatalError);
    }

    // Check that the dry-storage start time is not negative
    if (timeStartDryStorage_ < 0)
    {
        FatalErrorInFunction
            << nl
            << "Invalid dry-storage start time: " << timeStartDryStorage_ << " s." << nl
            << "The dry-storage start time must be non-negative." << nl
            << abort(FatalError);
    }

    // Check that the innerRadius_ provided is not negative
    if (innerRadius_ <= 0.0)
    {
        FatalErrorInFunction
            << nl
            << "The cladding inner radius found for patch: " << thinWallPatchName("geometry", "innerPatch") << " must be positive." << nl
            << "Check entries in constant/solverDict -> globalOptions -> dryStorage -> thinWallCorrection -> geometry" << nl
            << abort(FatalError);
    }

    // Check that the outerRadius_ provided is not negative
    if (outerRadius_ <= 0.0)
    {
        FatalErrorInFunction
            << nl
            << "The cladding outer radius found for patch: " << thinWallPatchName("geometry", "outerPatch") << " must be positive." << nl
            << "Check entries in constant/solverDict -> globalOptions -> dryStorage -> thinWallCorrection -> geometry" << nl
            << abort(FatalError);
    }

    // Check that the innerRadius_ is smaller than outerRadius_
    if (outerRadius_ <= innerRadius_)
    {
    FatalErrorInFunction
        << nl
        << "Invalid cladding geometry for thin-wall correction." << nl
        << "Inner radius = " << innerRadius_ << nl
        << "Outer radius = " << outerRadius_ << nl
        << "The outer radius must be larger than the inner radius." << nl
        << "Check entries in constant/solverDict -> globalOptions "
        << "-> dryStorage -> thinWallCorrection -> geometry" << nl
        << abort(FatalError);
    }
    
    // Check the range of the provided shearTolerance value is acceptable and that it is not too large
    if (shearTolerance_ <= 0.0)
    {
        FatalErrorInFunction
        << nl
        << "The value of shearTolerance must be positive." << nl
        << abort(FatalError);
    } else if((shearTolerance_ >= 0.5)){
        WarningInFunction
            << "shearTolerance = " << shearTolerance_
            << " is unusually large." << nl
            << "This parameter limits the ratio of shear stress to hoop stress "
            << "and is used to restrict the CIEMAT correlation to stress states "
            << "representative of pressurized-tube experiments." << nl
            << "A large value may extend the model beyond its intended "
            << "range of applicability." << endl;
    }

    // Check the range of the provided hoopTolerance value is acceptable and that it is not too large
    if (hoopTolerance_ <= 0.0)
    {
        FatalErrorInFunction
        << nl
        << "The value of hoopTolerance must be positive." << nl
        << abort(FatalError);
    } else if((hoopTolerance_ >= 1.0)){
        WarningInFunction
            << "hoopTolerance = " << hoopTolerance_
            << " is unusually large." << nl
            << "This parameter limits the ratio of radial/axial stresses to hoop stress "
            << "and is used to restrict the CIEMAT correlation to stress states "
            << "representative of pressurized-tube experiments." << nl
            << "A large value may extend the model beyond its intended "
            << "range of applicability." << endl;
    }

    // ---------------- Check that the model is z-r axisimmetric -------------------

    bool hasWedge = false;

    forAll(mesh_.boundaryMesh(), patchI)
    {
        if (isA<wedgePolyPatch>(mesh_.boundaryMesh()[patchI]))
        {
            hasWedge = true;
            break;
        }
    }

    if (!hasWedge)
    {
        FatalErrorInFunction
            << nl
            << "The ZircaloyCIEMAT creep model can only be used with "
            << "axisymmetric wedge meshes."
            << abort(FatalError);
    }
    // -----------------------------------------------------------------------------

    epsilonCreep_.oldTime();
    DepsilonCreep_.oldTime();

    if(lawDict.found("cladIrradiation"))
    {
        cladIrradiation_ = word(lawDict.lookup("cladIrradiation"));

        if (cladIrradiation_ == "Irradiated")
        {
            A = 300.0;
            B = 2.95;
            C = 1.5e4;
            D = 2.8e-22;

        }
        else if (cladIrradiation_ == "Non-Irradiated")
        {
            A = 6.0e4;
            B = 1.84;
            C = 1.5e4;
            D = 0.0;
        }
        else
        {
            FatalErrorInFunction
                << nl
                << "    Wrong \"cladIrradiation\" " << cladIrradiation_ << " for ZircaloyCIEMAT."
                << "Available choices are:" << nl
                << "    - Irradiated (default choice)" << nl
                << "    - Non-Irradiated" << nl
                << abort(FatalError);
        }
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::ZircaloyCIEMAT::~ZircaloyCIEMAT()
{
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::word Foam::ZircaloyCIEMAT::thinWallPatchName(const word& entrySubDict, const word& entryName) const
{
    return word(globalOpt_.dryStorageDict().subDict("thinWallCorrection").subDict(entrySubDict).lookup(entryName));
}

Foam::scalar Foam::ZircaloyCIEMAT::patchRadius
(
    const word& patchName
) const
{
    const label patchID =
        mesh_.boundaryMesh().findPatchID(patchName);

    if (patchID == -1)
    {
        FatalErrorInFunction
            << nl
            << "Cannot find patch \"" << patchName << "\"." << nl
            << "The patch is required to determine the cladding geometry "
            << "for the thin-wall correction." << nl
            << "Check constant/solverDict -> globalOptions -> dryStorage "
            << "-> thinWallCorrection -> geometry." << nl
            << abort(FatalError);
    }

    const polyPatch& patch =
        mesh_.boundaryMesh()[patchID];

    const labelList& pointLabels =
        patch.meshPoints();

    const vector pinDirection =
        globalOpt_.pinDirection();

    scalar rMin = GREAT;
    scalar rMax = -GREAT;

    label nPoints = pointLabels.size();

    forAll(pointLabels, pointI)
    {
        const point& p =
            mesh_.points()[pointLabels[pointI]];

        const vector radialVector =
            p - (p & pinDirection)*pinDirection;

        const scalar r = mag(radialVector);

        rMin = min(rMin, r);
        rMax = max(rMax, r);
    }

    // Parallel reduction
    reduce(rMin, minOp<scalar>());
    reduce(rMax, maxOp<scalar>());
    reduce(nPoints, sumOp<label>());

    if (nPoints == 0)
    {
        FatalErrorInFunction
            << nl
            << "Patch \"" << patchName
            << "\" does not contain any points." << nl
            << abort(FatalError);
    }

    const scalar radius = 0.5*(rMin + rMax);

    // Check that the selected patch is approximately cylindrical
    const scalar relativeVariation =
        (rMax - rMin)/max(radius, SMALL);

    if (relativeVariation > 1e-6)
    {
        FatalErrorInFunction
            << nl
            << "Patch \"" << patchName
            << "\" does not appear to have a constant cylindrical radius."
            << nl
            << "Minimum radius = " << rMin << nl
            << "Maximum radius = " << rMax << nl
            << "Relative variation = " << relativeVariation << nl
            << "Check the patch selected for the thin-wall correction."
            << nl
            << abort(FatalError);
    }

    return radius;
}

Foam::scalar Foam::ZircaloyCIEMAT::outerPressure() const
{
    const word patchName = thinWallPatchName("externalPressure", "patch");

    const label patchID =
        mesh_.boundaryMesh().findPatchID(patchName);

    if (patchID == -1)
    {
        FatalErrorInFunction
            << nl
            << "Cannot find external-pressure patch \""
            << patchName << "\"." << nl
            << "The patch is required for the CIEMAT thin-wall "
            << "stress correction." << nl
            << "Check constant/solverDict -> globalOptions -> dryStorage "
            << "-> thinWallCorrection -> externalPressure." << nl
            << abort(FatalError);
    }

    const fvPatchVectorField* pressurePatchField = nullptr;

    // First try total displacement field D
    if (mesh_.foundObject<volVectorField>("D"))
    {
        const volVectorField& D =
            mesh_.lookupObject<volVectorField>("D");

        const fvPatchVectorField& patchField =
            D.boundaryField()[patchID];

        if
        (
            isA<tractionDisplacementFvPatchVectorField>
            (
                patchField
            )
        )
        {
            pressurePatchField = &patchField;
        }
    }

    // If necessary, try incremental displacement DD
    if
    (
        pressurePatchField == nullptr
     && mesh_.foundObject<volVectorField>("DD")
    )
    {
        const volVectorField& DD =
            mesh_.lookupObject<volVectorField>("DD");

        const fvPatchVectorField& patchField =
            DD.boundaryField()[patchID];

        if
        (
            isA<tractionDisplacementFvPatchVectorField>
            (
                patchField
            )
        )
        {
            pressurePatchField = &patchField;
        }
    }

    if (pressurePatchField == nullptr)
    {
        FatalErrorInFunction
            << nl
            << "Patch \"" << patchName
            << "\" does not use a pressure-compatible mechanical "
            << "boundary condition." << nl
            << "Expected a boundary condition derived from "
            << "tractionDisplacementFvPatchVectorField." << nl
            << abort(FatalError);
    }

    const tractionDisplacementFvPatchVectorField& pressureBC =
        refCast<const tractionDisplacementFvPatchVectorField>
        (
            *pressurePatchField
        );

    const scalarField& pressure = pressureBC.pressure();

    scalar pMin = GREAT;
    scalar pMax = -GREAT;

    if (pressure.size())
    {
        pMin = min(pressure);
        pMax = max(pressure);
    }

    reduce(pMin, minOp<scalar>());
    reduce(pMax, maxOp<scalar>());

    if (pMin == GREAT || pMax == -GREAT)
    {
        FatalErrorInFunction
            << nl
            << "No pressure values are available on patch \""
            << patchName << "\"." << nl
            << abort(FatalError);
    }

    // CIEMAT thin-wall correction currently expects one pressure value
    const scalar pExternal = 0.5*(pMin + pMax);

    const scalar relativeVariation = (pMax - pMin)/max(mag(pExternal), scalar(1.0));

    if (relativeVariation > 1e-6)
    {
        FatalErrorInFunction
            << nl
            << "Pressure on patch \"" << patchName
            << "\" is not spatially uniform." << nl
            << "Minimum pressure = " << pMin << " Pa" << nl
            << "Maximum pressure = " << pMax << " Pa" << nl
            << "The current thin-wall correction requires a single "
            << "external-pressure value." << nl
            << abort(FatalError);
    }

    return pExternal;
}

Foam::scalar Foam::ZircaloyCIEMAT::thinWallCorrection(const scalar stress, const scalar pExternal) const{
    // Correcting the stress accounting for the discrepancy of the thin walled approximation 
    // used to obtain the correlation. The creep is measured on the outer radius but the stress
    // used is obtained from the thin walled approximation formula.

    // Stess at the outer radius: (from thick walled cylinder formulas)
    // r_i = inner radius
    // r_o = outer radius
    // sigma_tw = hoop stress with thin walled formula
    // P_o = Pressure out

    // To correct the sigma we simply calculate sigma_tw as function of sigma_hoop_out:
    // sigma_corr = ((ro + ri)/(2*ri))* (sigma_hoop_out + P_o)

    return ((outerRadius_ + innerRadius_)/(2*innerRadius_))*(stress + pExternal);
}

void Foam::ZircaloyCIEMAT::correctCreep
(
    volSymmTensorField& epsilonEl,
    const labelList& addr
)
{    

    // ---------------- Check if the fastFluence file is provided -------------------

    if(fastFluence_ == nullptr)
    {        
        if(mesh_.foundObject<volScalarField>(fastFluenceName_))
        {
            fastFluence_ = &mesh_.lookupObject<volScalarField>(fastFluenceName_);
        }

        // Warnings to the user
        else
        {
            FatalErrorInFunction
                << nl
                << "    Fast fluence field \"" << fastFluenceName_ << "\" requested by " 
                << "ZircaloyCIEMAT but not found in registry." << nl
                << abort(FatalError);
        }

        //- One-time sanity check on the fluence convention (expected n/cm2)
        const scalar phiMax = gMax(fastFluence_->internalField());

        Info<< "ZircaloyCIEMAT: max fastFluence = " << phiMax
            << " n/cm2, irradiation hardening factor exp(-D*phit) = "
            << exp(-D*phiMax) << endl;

        if (phiMax > 1.0e23)
        {
            WarningInFunction
                << "fastFluence max = " << phiMax
                << " exceeds any physical value in n/cm2 (OFFBEAT convention). "
                << "Input possibly in n/m2 -- hardening would be massively overestimated."
                << endl;
        }

        if (cladIrradiation_ == "Irradiated" && exp(-D*phiMax) > 0.95)
        {
            WarningInFunction
                << "exp(-D*phit) = " << exp(-D*phiMax)
                << " ~ 1: fluence has negligible hardening effect. Either the "
                << "cladding is barely irradiated (consider Non-Irradiated) or the "
                << "fluence field units/magnitude are wrong."
                << endl;
        }

    }   
    // -----------------------------------------------------------------------------

    // -----------------------------------------------------------------------------

    // ------------------------- Start of the calculation: -------------------------

    const volScalarField& mu(mesh_.lookupObject<volScalarField>("mu"));
    const volScalarField& lambda(mesh_.lookupObject<volScalarField>("lambda"));
    const volScalarField& Temp(mesh_.lookupObject<volScalarField>("T"));

    //- Time step [s]
    scalar deltaT(0);

    // Counters for the rejected cells:
    label nComprHoop(0);
    label nRejectedShear(0);
    label nRejectedHoop(0);


    if(mesh_.time().timeIndex() > 0)
    {
        const scalar timeVal = mesh_.time().value();
        deltaT = mesh_.time().deltaTValue();

        // Acquire the creep strain from the previous time step
        const symmTensorField& epsilonCreepOldI = epsilonCreep_.oldTime().internalField();

        // Acquire the fast fluence data
        const scalarField& fastFluenceI = fastFluence_->internalField();


        //---------------- Adjust elastic strain tensor by subtracting old creep values: ----------------

        forAll(addr, addrI)
        {
            const label cellI = addr[addrI];
            epsilonEl[cellI] -= epsilonCreepOldI[cellI];

            // Bondary points:
            const cell& c = mesh_.cells()[cellI];     
            forAll(c, faceI)
            {
                const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

                {
                    if (patchID > -1 and epsilonEl.boundaryField()[patchID].size())
                    {
                        const label faceID = mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                        // Acquire the creep strain from the previous time step
                        const symmTensorField& epsilonCreepOldP = epsilonCreep_.oldTime().boundaryField()[patchID];                       

                        symmTensorField& epsilonElP = epsilonEl.boundaryFieldRef()[patchID];
                        epsilonElP[faceID] -= epsilonCreepOldP[faceID];

                    }
                }   
            }
        }  
        
        //-----------------------------------------------------------------------------------------------

        //--------------- Initialize all values of DepsilonCreep, DepsilonCreepTheta, espilonCreep_ -------------

        if(mesh_.time().timeIndex() > timeIndex_)
        { 
            forAll(addr, addrI)
            {
                const label cellI = addr[addrI];

                // Internal points
                DepsilonCreepTheta_.ref()[cellI] *= 0;
                DepsilonCreep_.ref()[cellI] *= 0;
                epsilonCreep_.ref()[cellI] = epsilonCreep_.oldTime().internalField()[cellI];    // Initialization with the value at the previous time step

                const cell& c = mesh_.cells()[cellI];  

                forAll(c, faceI)
                {
                    const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

                    {
                        if (patchID > -1 and epsilonEl.boundaryField()[patchID].size())
                        {
                            const label faceID = mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                            scalarField& DepsilonCreepThetaP = DepsilonCreepTheta_.boundaryFieldRef()[patchID];
                            symmTensorField& DepsilonCreepP = DepsilonCreep_.boundaryFieldRef()[patchID];

                            DepsilonCreepP[faceID] *= 0;
                            DepsilonCreepThetaP[faceID] *= 0;

                            symmTensorField& epsilonCreepP = epsilonCreep_.boundaryFieldRef()[patchID];
                            const symmTensorField& epsilonCreepOldP = epsilonCreep_.oldTime().boundaryField()[patchID];
                            epsilonCreepP[faceID] = epsilonCreepOldP[faceID];   // Initialization with the value at the previous time step

                        }
                    }
                }
            }

            timeIndex_ = mesh_.time().timeIndex();
        }

        //-----------------------------------------------------------------------------------------------

        scalar maxStress(0);
        scalar maxTemp(0);
        scalar maxRate(0);

        //--------------- Calculation of the Creep Strain for the current time step: --------------------

        // Acquire the external pressure for the thinWall stress correction
        const scalar pExternal = outerPressure();

        forAll(addr, addrI)
        {
            const label cellI = addr[addrI];

            // Acquire the stress tensor from the elastic strains
            const symmTensor sigmaI = 2*mu[cellI]*epsilonEl[cellI] + lambda[cellI]*tr(epsilonEl[cellI])*I;
            const symmTensor devSigmaI = dev(sigmaI);


            // ---------------------- Verify the applicability of the CIEMAT model: ----------------------

            const scalar sigmaThetaI = sigmaI.yy();  // yy component [Pa] (exlude negative values)
            const scalar maxSigmaThetaI = max(mag(sigmaThetaI), SMALL);

            
            //- Cleanup action for a rejected cell: reset the cell AND all its
            //  boundary faces to "no creep this step" (faces are computed inside
            //  the accepted path below, so they would otherwise keep stale values).
            auto rejectThisCell = [&]()
            {
                rejectCreep
                (
                    cellI,
                    DepsilonCreepTheta_.ref(),
                    DepsilonCreep_.ref(),
                    epsilonCreep_.ref(),
                    epsilonCreepOldI
                );

                const cell& c = mesh_.cells()[cellI];

                forAll(c, faceI)
                {
                    const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

                    if (patchID > -1 and epsilonEl.boundaryField()[patchID].size())
                    {
                        const label faceID =
                        mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                        rejectCreep
                        (
                            faceID,
                            DepsilonCreepTheta_.boundaryFieldRef()[patchID],
                            DepsilonCreep_.boundaryFieldRef()[patchID],
                            epsilonCreep_.boundaryFieldRef()[patchID],
                            epsilonCreep_.oldTime().boundaryField()[patchID]
                        );
                    }
                }
            };

            // Check 1: Do not apply the CIEMAT correlation if the hoop stresses are compressive
            if (sigmaThetaI <= 0.0){
                ++nComprHoop;
                rejectThisCell();
                continue;
            }

            // Check 2: Deviation components of the stress tensor must be sufficiently small compared to the hoop stresses
            // - Ensures that this correlation is not applied to locations in which the stress field is significantly different 
            //   from the conditions of "pressurized tube" for which the correlation has been derived
            const scalar tau = sqrt(sqr(sigmaI.xy()) + sqr(sigmaI.xz()) + sqr(sigmaI.yz()));    // <--- OPEN POINT: use the deviatoric stress instead of the full stress tensor?
            const scalar etaShear = tau/maxSigmaThetaI;

            if (etaShear > shearTolerance_){
                ++nRejectedShear;
                rejectThisCell();
                continue;}


            // Check 3: Dominance of hoop stresses with respect to the other stress components
            // - Ensures that this correlation is not applied to locations in which the stress field is significantly different 
            //   from the conditions of "pressurized tube" for which the correlation has been derived
            const scalar sigmaMax = max(mag(sigmaI.xx()), mag(sigmaI.zz()));
            const scalar stressRatio = max(sigmaMax,SMALL)/maxSigmaThetaI;

            if (stressRatio > hoopTolerance_){
                ++nRejectedHoop;
                rejectThisCell();
                continue;}

            // --------------------------------------------------------------------------------------------
            

            //- Calculate the von Mises stress [Pa]
            const scalar sigmaEff = min( sqrt((3.0/2.0)*magSqr(devSigmaI)), 3e10);
            maxStress = max(sigmaEff, maxStress);

            //- Reference to temperature field [K]
            const scalar T = min(Temp.internalField()[cellI], 700.0);
            maxTemp = max(T, maxTemp);


            //- Calculate the creep strain rate in the azimuthal direction with the CIEMAT correlation
            
            // const scalar phiIT = fastFluenceI[cellI] / 10000.0;     // m^2 --> cm^2

            //- Fast fluence [n/cm2, E > 1 MeV]. OFFBEAT case convention stores
            //  fastFluence directly in n/cm2 (see ZircaloyLimback: A2 [n/cm2]^-A3,
            //  field used unconverted). D is in cm2/n (CIEMAT Table 1 and 3).
            const scalar phiIT = fastFluenceI[cellI];

            // thinWall correction of the stresses
            const scalar sigmaThetaICorr = thinWallCorrection(sigmaThetaI, pExternal);

            // --- CIEMAT formula:              

            //- CIEMAT coefficient f = f1(sigma)*f2(T)*f3(phi*t)   [%/hr^0.5]
            //  Correlation: depsTheta/dt = f * t^-0.5  (t in hours)
            const scalar f = 0.5*A*pow(sigmaThetaICorr/1.0e6, B) * exp(-C/T) * exp(-D*phiIT);

            
            //- Step endpoints in the correlation's time unit [hr]
            const scalar t2 = (timeVal - timeStartDryStorage_)/3600.0;
            const scalar t1 = max(t2 - deltaT/3600.0, 0.0);

            //- Exact integral of f*t^-0.5 over [t1, t2], converted % -> strain fraction
            DepsilonCreepTheta_.ref()[cellI] = 2.0*f*(sqrt(t2) - sqrt(t1)) / 100.0;

            //- Average rate over the step [1/s] (diagnostic only)
            maxRate = max(DepsilonCreepTheta_.internalField()[cellI]/max(deltaT, SMALL), maxRate);

            //- Calculate the equivalent creep increment from the inverse of the Prandtl-Reuss formula for the azimuthal component
            const scalar p = tr(sigmaI)/3.0;
            const scalar DepsilonCreepEqI = 2.0/3.0 * sigmaEff / max(mag(sigmaThetaI - p), SMALL) * DepsilonCreepTheta_[cellI]; // It was signaled that maybe it's better to use:creepRateThetaI*deltaT instead of DepsilonCreepTheta_[cellI]


            //- Calculate the increment in the creep-strain tensor from the Prandtl-Reuss formula 
            DepsilonCreep_.ref()[cellI] = 1.5 * DepsilonCreepEqI * devSigmaI / max(sigmaEff, SMALL);

            //- Update the creep strain tensor
            epsilonCreep_.ref()[cellI] = epsilonCreepOldI[cellI] + DepsilonCreep_[cellI];


            //--------------- Calculation of the Creep Strain at the boundary: --------------------

            const cell& c = mesh_.cells()[cellI];  

            forAll(c, faceI)
            {
                const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);

                {
                    if (patchID > -1 and epsilonEl.boundaryField()[patchID].size())
                    {
                        const label faceID = mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);

                        //- Phisical quantities at the boundary used for te calculations
                        const scalarField& Tp = Temp.boundaryField()[patchID];
                        const scalarField& muP = mu.boundaryField()[patchID];
                        const scalarField& lambdaP = lambda.boundaryField()[patchID];
                        const scalarField& fastFluenceP = fastFluence_->boundaryField()[patchID];

                        const symmTensorField& epsilonElP = epsilonEl.boundaryField()[patchID];
                        const symmTensorField& epsilonCreepOldP = epsilonCreep_.oldTime().boundaryField()[patchID];

                        //- Variables modified during the iterations
                        scalarField& DepsilonCreepThetaP = DepsilonCreepTheta_.boundaryFieldRef()[patchID];
                        symmTensorField& DepsilonCreepP = DepsilonCreep_.boundaryFieldRef()[patchID];
                        symmTensorField& epsilonCreepP = epsilonCreep_.boundaryFieldRef()[patchID];

                        //- Calculate the von Mises stress [Pa]
                        const symmTensor sigmaPI = 2*muP[faceID]*epsilonElP[faceID] + lambdaP[faceID]*tr(epsilonElP[faceID])*I;
                        const symmTensor devSigmaPI = dev(sigmaPI);
                        const scalar sigmaEffP = min(sqrt((3.0/2.0)*magSqr(devSigmaPI)), 3e10);


                        // ---------------------- Verify the applicability of the CIEMAT model: ----------------------
                        const scalar sigmaThetaP = sigmaPI.yy(); // yy component   [Pa]
                        const scalar maxSigmaThetaP = max(mag(sigmaThetaP), SMALL);

                        // Check 1: Do not apply the CIEMAT correlation if the hoop stresses are compressive
                        if (sigmaThetaP <= 0.0){
                            ++nComprHoop;
                            rejectCreep(faceID, DepsilonCreepThetaP,
                                        DepsilonCreepP, epsilonCreepP,
                                        epsilonCreepOldP);
                            continue;
                        }

                        // Check 2: Deviation components of the tress tensor are sufficiently small compared to the hoop stresses
                        // - Ensures that this correlation is not applied to locations in which the stress field is significantly different 
                        //   from the conditions of "pressurized tube" for which the correlation has been derived
                        const scalar tauP = sqrt(sqr(sigmaPI.xy()) + sqr(sigmaPI.xz()) + sqr(sigmaPI.yz()));    // <--- OPEN POINT: use the deviatoric stress instead of the full stress tensor?
                        const scalar etaShearP = tauP/maxSigmaThetaP;

                        if (etaShearP > shearTolerance_){
                            ++nRejectedShear;
                            rejectCreep(faceID, DepsilonCreepThetaP,
                                        DepsilonCreepP, epsilonCreepP,
                                        epsilonCreepOldP);
                            continue;}


                        // Check 3: Dominance of hoop stresses with respect to the other stress components
                        // - Ensures that this correlation is not applied to locations in which the stress field is significantly different 
                        //   from the conditions of "pressurized tube" for which the correlation has been derived
                        const scalar sigmaMaxP = max(mag(sigmaPI.xx()), mag(sigmaPI.zz()));
                        const scalar stressRatioP = max(sigmaMaxP, SMALL)/maxSigmaThetaP;

                        if (stressRatioP > hoopTolerance_){
                            ++nRejectedHoop;
                            rejectCreep(faceID, DepsilonCreepThetaP,
                                        DepsilonCreepP, epsilonCreepP,
                                        epsilonCreepOldP);
                            continue;}

                        // --------------------------------------------------------------------------------------------


                        //- Reference to temperature field [K] and fast fluence field [n/cm2]
                        // const scalar TP = min(Tp[faceID], 700.0);
                        const scalar TP = Tp[faceID];
                        // const scalar phiPT = fastFluenceP[faceID] / 10000.0;     // m^2 --> cm^2
                        const scalar phiPT = fastFluenceP[faceID];

                        // thinWall correction of the stresses
                        const scalar sigmaThetaPCorr = thinWallCorrection(sigmaThetaP, pExternal);
                        
                        // --- CIEMAT formula:   

                        //- CIEMAT coefficient f = f1(sigma)*f2(T)*f3(phi*t)   [%/hr^0.5]
                        //  Correlation: depsTheta/dt = f * t^-0.5  (t in hours)
                        const scalar fP = 0.5*A*pow(sigmaThetaPCorr/1.0e6, B) * exp(-C/TP) * exp(-D*phiPT);


                        //- Step endpoints in the correlation's time unit [hr]
                        const scalar t2 = (timeVal - timeStartDryStorage_)/3600.0;
                        const scalar t1 = max(t2 - deltaT/3600.0, 0.0);

                        //- Exact integral of f*t^-0.5 over [t1, t2], converted % -> strain fraction
                        DepsilonCreepThetaP[faceID] = 2.0*fP*(sqrt(t2) - sqrt(t1)) / 100.0;

                        //- Calculate the equivalent creep increment from the inverse of the Prandtl-Reuss formula for the azimuthal component
                        const scalar p = tr(sigmaPI)/3.0;
                        const scalar DepsilonCreepEqP = 2.0/3.0 * sigmaEffP / max(mag(sigmaThetaP - p), SMALL) * DepsilonCreepThetaP[faceID];


                        //- Calculate the increment in the creep-strain tensor from the Prandtl-Reuss formula 
                        DepsilonCreepP[faceID] = 1.5 * DepsilonCreepEqP * devSigmaPI / max(sigmaEffP, SMALL);

                        //- Update the creep strain tensor
                        epsilonCreepP[faceID] = epsilonCreepOldP[faceID] + DepsilonCreepP[faceID];

                    }
                }
            }
        }

    }    
    
    // -------- Update the elastic strain following the creep increment of the current time-step -----------

    forAll(addr, addrI)
    {
        const label cellI = addr[addrI];

        epsilonEl[cellI] -= DepsilonCreep_.internalField()[cellI];     
        
        const cell& c = mesh_.cells()[cellI];         

        forAll(c, faceI)
        {
            const label patchID = mesh_.boundaryMesh().whichPatch(c[faceI]);   

            {
                if (patchID > -1 and epsilonEl.boundaryField()[patchID].size())
                {
                    const label faceID = 
                    mesh_.boundaryMesh()[patchID].whichFace(c[faceI]);
                    
                    symmTensorField& epsilonElP = epsilonEl.boundaryFieldRef()[patchID];
                    const symmTensorField& DepsilonCreepP = DepsilonCreep_.boundaryField()[patchID];

                    epsilonElP[faceID] -= DepsilonCreepP[faceID];
                }
            }   
        }
    }  
    
    // --------------- Print the number of rejected cells  --------------
    if (nComprHoop)
    {
    WarningInFunction
        << nComprHoop
        << " cells skipped because hoop stress are compressive."
        << endl;
    }

    if (nRejectedShear)
    {
    WarningInFunction
        << nRejectedShear
        << " cells skipped because of excessive shear stresses."
        << endl;
    }

    if (nRejectedHoop)
    {
    WarningInFunction
        << nRejectedHoop
        << " cells skipped because hoop stress is not dominant."
        << endl;
    }
}


// ************************************************************************* //


