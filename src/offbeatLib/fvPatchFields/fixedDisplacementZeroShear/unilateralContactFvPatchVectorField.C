/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2004-2007 Hrvoje Jasak
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 2 of the License, or (at your
    option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM; if not, write to the Free Software Foundation,
    Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307 USA

\*---------------------------------------------------------------------------*/

#include "unilateralContactFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "transformField.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Default activation offset relative to the cell size: faces within this
// distance of the plane count as touching (a round-off-sized offset lets
// faces that start on the plane chatter between open and closed)
static const scalar defaultContactRelOffset(1e-5);

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

unilateralContactFvPatchVectorField::
unilateralContactFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    solidDirectionMixedFvPatchVectorField(p, iF),
    traction_(p.size(), vector::zero),
    pressure_(p.size(), 0),
    totalTraction_(p.size(), vector::zero),
    totalTraction0_(),
    relax_(1),
    // w_(p.size(), 1.0),
    currentTime_(db().time().value()),
    planeNormal_(vector::zero),
    planePoint_(vector::zero),
    contactRelRampWidth_(SMALL),
    contactRelOffset_(defaultContactRelOffset),
    penaltyScaleFactor_(1),
    tolerance_(0),
    gasOnClosedFaces_(true),
    gapPressure_(false),
    gapPressureSet_(false),
    maxFlips_(0),
    keepOneClosed_(false),
    nFlips_(p.size(), 0),
    closed_(p.size(), false),
    report_(false),
    closedFraction_(-1),
    maxPenetration_(0),
    normalForce_(0)
{}


unilateralContactFvPatchVectorField::
unilateralContactFvPatchVectorField
(
    const unilateralContactFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper,
    const bool mappingRequired
)
:
    solidDirectionMixedFvPatchVectorField(ptf, p, iF, mapper),
    traction_(ptf.traction_),
    pressure_(ptf.pressure_),
    totalTraction_(ptf.totalTraction_),
    totalTraction0_(ptf.totalTraction0_),
    relax_(ptf.relax_),
    // w_(ptf.w_),
    currentTime_(ptf.currentTime_),
    planeNormal_(ptf.planeNormal_),
    planePoint_(ptf.planePoint_),
    contactRelRampWidth_(ptf.contactRelRampWidth_),
    contactRelOffset_(ptf.contactRelOffset_),
    penaltyScaleFactor_(ptf.penaltyScaleFactor_),
    tolerance_(ptf.tolerance_),
    gasOnClosedFaces_(ptf.gasOnClosedFaces_),
    gapPressure_(ptf.gapPressure_),
    gapPressureSet_(ptf.gapPressureSet_),
    maxFlips_(ptf.maxFlips_),
    keepOneClosed_(ptf.keepOneClosed_),
    nFlips_(p.size(), 0),
    closed_(p.size(), false),
    report_(ptf.report_),
    closedFraction_(-1),
    maxPenetration_(0),
    normalForce_(0)
{
    w_ = 0;

    if (mappingRequired)
    {
        if (mapper.hasUnmapped())
        {
            traction_ = vector::zero;
            totalTraction_ = vector::zero;
            pressure_ = 0.0;
        }

    #ifdef OPENFOAMFOUNDATION
        mapper(traction_, ptf.traction_);
        mapper(totalTraction_, ptf.totalTraction_);
        mapper(pressure_, ptf.pressure_);
    #elif OPENFOAMESI
        traction_.autoMap(mapper);
        totalTraction_.autoMap(mapper);
        pressure_.autoMap(mapper);
    #endif
    }
}


unilateralContactFvPatchVectorField::
unilateralContactFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict,
    const bool valueRequired
)
:
    solidDirectionMixedFvPatchVectorField(p, iF),
    traction_(p.size(), vector::zero),
    pressure_(p.size(), 0),
    totalTraction_(p.size(), vector::zero),
    totalTraction0_(),
    relax_(dict.lookupOrDefault<scalar>("relax", 1)),
    // w_(p.size(), 1.0),
    currentTime_(db().time().value()),
    planeNormal_(vector::zero),
    planePoint_(vector::zero),
    contactRelRampWidth_(dict.lookupOrDefault<scalar>(
        "contactRelRampWidth", 
        dict.lookupOrDefault<scalar>("relTolerance", SMALL)
    )),
    contactRelOffset_(dict.lookupOrDefault<scalar>
    (
        "contactRelOffset",
        defaultContactRelOffset
    )),
    penaltyScaleFactor_(dict.lookupOrDefault<scalar>("penaltyScaleFactor", 1)),
    tolerance_(dict.lookupOrDefault<scalar>("tolerance", 0)),
    gasOnClosedFaces_(dict.lookupOrDefault<bool>("gasOnClosedFaces", true)),
    gapPressure_(dict.lookupOrDefault<bool>("gapPressure", false)),
    gapPressureSet_(dict.found("gapPressure")),
    maxFlips_(dict.lookupOrDefault<label>("maxFlips", 0)),
    keepOneClosed_(dict.lookupOrDefault<bool>("keepOneClosed", false)),
    nFlips_(p.size(), 0),
    closed_(p.size(), false),
    report_(dict.lookupOrDefault<bool>("report", true)),
    closedFraction_(-1),
    maxPenetration_(0),
    normalForce_(0)
{
    //- Read refValue if present (otherwise equal)
    if (dict.found("refValue"))
    {
        refValue() =
        (
            vectorField("refValue", dict, p.size())
        );
    }
    else
    {
        refValue() =
        (
            vectorField("value", dict, p.size())
        );
    }

    //- Read gradient if present (otherwise zero gradient)
    if (dict.found("refGradient"))
    {
        refGrad() =
        (
            vectorField("refGradient", dict, p.size())
        );
    }
    else
    {
        refGrad() = vector::zero;
    }

    if (dict.found("traction"))
    {
        traction_ =         
        (
            vectorField("traction", dict, p.size())
        );
    }

    if (dict.found("pressure"))
    {
        pressure_ =         
        (
            scalarField("pressure", dict, p.size())
        );
    }

    // Gas pressure from the gapGas model, if selected
    setGapPressure();

    // Read totalTraction field if present in dictionary
    if (dict.found("totalTraction"))
    {
        totalTraction_ = vectorField("totalTraction" , dict, p.size());
    }

    if (dict.found("planeNormal"))
    {
#ifdef OPENFOAMFOUNDATION        
        planeNormal_ = dict.lookup<vector>("planeNormal");
#elif OPENFOAMESI
        planeNormal_ = dict.get<vector>("planeNormal");
#endif    
    }
    else
    {
        planeNormal_ = gSum(patch().nf()*patch().magSf())/gSum(patch().magSf());
    }

    if (dict.found("planePoint"))
    {
        planePoint_ = dict.lookupOrDefault<vector>("planePoint", vector::zero);
    }
    else
    {
        if(p.size())
        {     
            vectorField Cf = patch().Cf();
            
            if (db().foundObject<fvMesh>("referenceMesh"))
            {
                const fvMesh& refMesh =  db().lookupObject<fvMesh>("referenceMesh");
                Cf = refMesh.C().boundaryField()[patch().index()];
            }
            
            scalar minDist = (Cf[0] & (-planeNormal_));
            int index=0;
            
            forAll(Cf, faceI)
            {
                if( (Cf[faceI] & (-planeNormal_)) < minDist)
                {
                    minDist = (Cf[faceI] & (-planeNormal_));
                    index = faceI;
                }
            }
            
            planePoint_ = Cf[index];
        }
    }
    
    // Crate old totalTraction vector for DD solvers
    if(internalField().name() == "DD")
    {
#ifdef OPENFOAMFOUNDATION         
        totalTraction0_.set(new vectorField(p.size(), vector::zero));
#elif OPENFOAMESI
        totalTraction0_.reset(new vectorField("totalTraction", dict, p.size()));
#endif      
    }

    this->valueFraction() = sqr(planeNormal_);
    
    Field<vector> normalValue = transform(valueFraction(), refValue());

    Field<vector> gradValue =
        this->patchInternalField() + refGrad()/this->patch().deltaCoeffs();

    const symmTensorField valueFractionCopy = valueFraction();
    Field<vector> transformGradValue = 
        transform(I - valueFractionCopy, gradValue);

    Field<vector>::operator=(normalValue + transformGradValue);

    if(dict.found("weights"))
    {
        w_ = scalarField("weights" , dict, p.size());
    }

    // else
    // {
    //     // Penetration with sign (positive if penetrating)
    //     scalarField pen = (Df + Cf - planePoint_) & planeNormal_;   

    //     // Cap penetration pen >= 0
    //     pen = max(pen, scalar(0.0));

    //     // Smoothing distance
    //     scalarField deltaPen = contactRelRampWidth_/patch().deltaCoeffs();
        
    //     // Smooth coefficient, goes from 0 (just touching) to 1 (penetration >= deltaPen)
    //     scalarField s = pen / deltaPen;
        
    //     // clamp: s ∈ [0,1]
    //     s = min(s, scalar(1.0));  

        
    //     // s = 0          -> wNew = 1.0 (no contact)
    //     // s = 1          -> wNew = contactWeight (full contact)
    //     // 0 < s < 1      -> smooth transition inside contact
    //     scalarField contactWeight = 1.0 - Rp/(Rp + Rs);
    //     scalarField wNew = (1.0 - s)*1.0 + s*contactWeight;
        
    //     // Relaxation
    //     w_ = relax_*wNew + (1.0 - relax_)*w_;
    // }
}


unilateralContactFvPatchVectorField::
unilateralContactFvPatchVectorField
(
    const unilateralContactFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    solidDirectionMixedFvPatchVectorField(ptf, iF),
    traction_(ptf.traction_),
    pressure_(ptf.pressure_),
    totalTraction_(ptf.totalTraction_),
    totalTraction0_(),
    relax_(ptf.relax_),
    // w_(ptf.w_),
    currentTime_(ptf.currentTime_),
    planeNormal_(ptf.planeNormal_),
    planePoint_(ptf.planePoint_),
    contactRelRampWidth_(ptf.contactRelRampWidth_),
    contactRelOffset_(ptf.contactRelOffset_),
    penaltyScaleFactor_(ptf.penaltyScaleFactor_),
    tolerance_(ptf.tolerance_),
    gasOnClosedFaces_(ptf.gasOnClosedFaces_),
    gapPressure_(ptf.gapPressure_),
    gapPressureSet_(ptf.gapPressureSet_),
    maxFlips_(ptf.maxFlips_),
    keepOneClosed_(ptf.keepOneClosed_),
    nFlips_(ptf.nFlips_),
    closed_(ptf.closed_),
    report_(ptf.report_),
    closedFraction_(ptf.closedFraction_),
    maxPenetration_(ptf.maxPenetration_),
    normalForce_(ptf.normalForce_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// Map from self
void unilateralContactFvPatchVectorField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    solidDirectionMixedFvPatchVectorField::autoMap(m);
#ifdef OPENFOAMFOUNDATION
    m(traction_, traction_);
    m(pressure_, pressure_);
    m(totalTraction_, totalTraction_);
#elif OPENFOAMESI    
    traction_.autoMap(m);
    totalTraction_.autoMap(m);
    pressure_.autoMap(m);
#endif    
}


// Reverse-map the given fvPatchField onto this fvPatchField
void unilateralContactFvPatchVectorField::rmap
(
    const fvPatchField<vector>& ptf,
    const labelList& addr
)
{
    solidDirectionMixedFvPatchVectorField::rmap(ptf, addr);

    const unilateralContactFvPatchVectorField& dmptf =
        refCast<const unilateralContactFvPatchVectorField>(ptf);

    traction_.rmap(dmptf.traction_, addr);
    pressure_.rmap(dmptf.pressure_, addr);
    totalTraction_.rmap(dmptf.totalTraction_, addr);
}


void unilateralContactFvPatchVectorField::setGapPressure()
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();

    if (!mesh.foundObject<gapGasModel>("gapGas"))
    {
        return;
    }

    const gapGasModel& gapGas = mesh.lookupObject<gapGasModel>("gapGas");

    const bool noGas = (gapGas.type() == "none");

    if (!noGas && !gapPressureSet_)
    {
        FatalErrorInFunction
            << "unilateralContact " << patch().name()
            << ": a gapGas model of type " << gapGas.type()
            << " exists, so the keyword gapPressure (true/false) is required"
            << exit(FatalError);
    }

    if (noGas && gapPressure_)
    {
        FatalErrorInFunction
            << "unilateralContact " << patch().name()
            << ": gapPressure is true but the gapGas model is none"
            << exit(FatalError);
    }

    if (gapPressure_)
    {
        pressure_ = gapGas.p();
    }
}


void unilateralContactFvPatchVectorField::updateStatistics
(
    const vectorField& Cf,
    const scalarField& contactWeight
)
{
    const vector nPlane(planeNormal_/mag(planeNormal_));
    const scalarField& magSf = patch().magSf();

    // Closed faces: contact weight below the middle of its range
    scalarField closedArea(magSf.size(), 0.0);

    forAll(closedArea, facei)
    {
        if (w_[facei] < 0.5*(1.0 + contactWeight[facei]))
        {
            closedArea[facei] = magSf[facei];
        }
    }

    closedFraction_ = gSum(closedArea)/max(gSum(magSf), VSMALL);

    // Penetration from the face displacement of the last evaluation
    vectorField Dface(*this);

    if (internalField().name() == "DD")
    {
        Dface +=
            db().lookupObject<volVectorField>("D").oldTime()
           .boundaryField()[patch().index()];
    }

    const scalarField penetration((Dface + Cf - planePoint_) & nPlane);

    scalar maxPen = 0;

    forAll(penetration, facei)
    {
        if (closedArea[facei] > 0)
        {
            maxPen = max(maxPen, penetration[facei]);
        }
    }

    maxPenetration_ = returnReduce(maxPen, maxOp<scalar>());

    // Normal contact force on the closed faces
    normalForce_ = 0;

    if (db().foundObject<volSymmTensorField>("sigma"))
    {
        const symmTensorField& sigma =
            patch().lookupPatchField<volSymmTensorField, symmTensor>("sigma");

        normalForce_ = -gSum(closedArea*(nPlane & (sigma & nPlane)));
    }
}


void unilateralContactFvPatchVectorField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }
    
    // Find whether or not the simulation usese a small-strain incremental
    // solver with mesh update, to apply a special treatement
    bool smallStrainIncUpdated = false;
    if( (internalField().name() == "DD") and 
        not(patch().boundaryMesh().mesh().foundObject<volTensorField>("Finv")))
    {
        smallStrainIncUpdated = true;
    }
    
    // Update old totalTraction vector
    if(db().time().value() > currentTime_)
    {
        if(smallStrainIncUpdated)
        {
            totalTraction0_() = totalTraction_;
        }

        // Statistics of the converged previous time step
        if (report_ && closedFraction_ >= 0)
        {
            Info<< "unilateralContact " << patch().name()
                << " (t = " << currentTime_ << " s): closed area "
                << 100*closedFraction_ << " %, max penetration "
                << maxPenetration_ << " m, normal force "
                << normalForce_ << " N" << endl;
        }

        nFlips_ = 0;
        currentTime_ = db().time().value();
    }

    // Patch normal 
    vectorField n(patch().nf());
    vectorField nCurrent(n);
    
    if(patch().boundaryMesh().mesh().foundObject<volTensorField>("Finv"))
    {
        const tensorField& Finv =
        patch().boundaryMesh().mesh().foundObject<fvMesh>("referenceMesh") ?
        patch().lookupPatchField<volTensorField, tensor>("relFinv") :
        patch().lookupPatchField<volTensorField, tensor>("Finv");
        
        // Patch unit normals (deformed configuration)
        nCurrent = (Finv.T() & n);
        nCurrent /= mag(nCurrent);
    };


    // Include the gap gas pressure, if selected
    setGapPressure();

    if
    (
        gapPressure_
     && !patch().boundaryMesh().mesh().foundObject<gapGasModel>("gapGas")
    )
    {
        FatalErrorInFunction
            << "unilateralContact " << patch().name()
            << ": gapPressure is true but there is no gapGas model"
            << exit(FatalError);
    }

    // Set gradient to force zero shear traction
    const fvPatchField<scalar>& mu =
        patch().lookupPatchField<volScalarField, scalar>("mu");

    const fvPatchField<scalar>& lambda =
        patch().lookupPatchField<volScalarField, scalar>("lambda");
        
    scalarField K =
            patch().lookupPatchField<volScalarField, scalar>("threeK")/3;
        
    const fvPatchField<tensor>& sigmaExp = 
        smallStrainIncUpdated ?
        patch().lookupPatchField<volTensorField, tensor>("DSigmaExp") :
        patch().lookupPatchField<volTensorField, tensor>("sigmaExp");
    
    // Set 2mu+lambda field
    scalarField twoMuLambda(2*mu + lambda);
    
    // Patch resistance
    scalarField Rp = 1/patch().deltaCoeffs()/max(twoMuLambda, SMALL);

    // Spring-contact resistance (penalty-like)
    scalarField Rs = 1/patch().deltaCoeffs()/max(penaltyScaleFactor_*K, SMALL);

    scalarField contactWeight = 1.0 - Rp/(Rp + Rs);

    if (gasOnClosedFaces_)
    {
        totalTraction_ = traction_ - pressure_*nCurrent;
    }
    else
    {
        // Open fraction from the previous update: 1 open, 0 closed
        scalarField omega(patch().size(), 1.0);

        forAll(omega, facei)
        {
            const scalar closedRange = 1.0 - contactWeight[facei];

            if (closedRange > SMALL)
            {
                omega[facei] =
                    min
                    (
                        max((w_[facei] - contactWeight[facei])/closedRange, 0),
                        1
                    );
            }
        }

        totalTraction_ = traction_ - omega*pressure_*nCurrent;
    }
    vectorField deltaTraction(patch().size(), vector::zero);
    if(smallStrainIncUpdated)
    {        
        deltaTraction = totalTraction_ - totalTraction0_();   

        // Absolute threshold in Pascals (adjust based on your case)
        scalar absTol = 1e-6;  
        scalar relTol = 10 * SMALL;  

        forAll(deltaTraction, i)
        {
            scalar refValue = mag(totalTraction_[i]);
            scalar tol = max(absTol, relTol * refValue); 

            if (mag(deltaTraction[i]) < tol)
            {
                deltaTraction[i] = vector::zero;
            }
        }
    }

    // Calculate normal component of displacement
    vectorField Df = smallStrainIncUpdated ?
    (patchInternalField() - Rp*(n & sigmaExp) + Rp*deltaTraction) :
    (patchInternalField() - Rp*(n & sigmaExp) + Rp*totalTraction_);
    
    if (internalField().name() == "DD")
    {
        const fvPatchVectorField& Doldf =
        db().lookupObject<volVectorField>("D").oldTime().boundaryField()[patch().index()];

        Df += Doldf;
    }

    vectorField Cf =
    db().foundObject<fvMesh>("referenceMesh") ?
    db().lookupObject<fvMesh>("referenceMesh").boundaryMesh()[patch().index()].faceCentres() :
    patch().Cf();

    // Physical signed gap
    scalarField gap = ((Df + Cf - planePoint_) & planeNormal_);

    // activation offset (dimensionless -> length via deltaCoeffs)
    scalarField offset = contactRelOffset_/patch().deltaCoeffs();

    if (tolerance_ > 0)
    {
        offset += tolerance_;
    }

    // effective penetration-like measure (with positive/negative offset)
    scalarField pen = max(gap + offset, scalar(0.0));

    // Smoothing distance
    scalarField deltaPen(contactRelRampWidth_/(patch().deltaCoeffs()));

    // Smooth coefficient, goes from 0 (just touching) to 1 (penetration >= deltaPen)
    scalarField s = pen / deltaPen;

    // clamp: s ∈ [0,1]
    s = min(s, scalar(1.0));

    // s = 0          -> wNew = 1.0 (no contact)
    // s = 1          -> wNew = contactWeight (full contact)
    // 0 < s < 1      -> smooth transition inside contact
    scalarField wNew = (1.0 - s)*1.0 + s*contactWeight;

    if (nFlips_.size() != w_.size())
    {
        nFlips_.setSize(w_.size(), 0);
        closed_.setSize(w_.size(), false);
    }

    // Guard: if every face that was closed would open in this update, the
    // previously closed face closest to contact (largest gap + offset) stays
    // closed, so the body never loses its whole support at once
    if (keepOneClosed_)
    {
        label nWasClosed(0);
        label nClosedNew(0);
        scalar best(-GREAT);

        forAll(wNew, facei)
        {
            if (wNew[facei] < 0.5*(1.0 + contactWeight[facei]))
            {
                nClosedNew++;
            }

            if (closed_[facei])
            {
                nWasClosed++;
                best = max(best, gap[facei] + offset[facei]);
            }
        }

        reduce(nWasClosed, sumOp<label>());
        reduce(nClosedNew, sumOp<label>());
        reduce(best, maxOp<scalar>());

        if (nWasClosed > 0 && nClosedNew == 0)
        {
            forAll(wNew, facei)
            {
                if (closed_[facei] && gap[facei] + offset[facei] >= best)
                {
                    wNew[facei] = contactWeight[facei];
                }
            }

            if (report_)
            {
                Info<< "unilateralContact " << patch().name()
                    << ": all " << nWasClosed << " closed faces would open,"
                    << " the one closest to contact is kept closed" << endl;
            }
        }
    }

    // Count open/close switches; faces that switched more than maxFlips_
    // times in this time step keep their state until the next one
    forAll(wNew, facei)
    {
        const bool closedNew =
            wNew[facei] < 0.5*(1.0 + contactWeight[facei]);

        if (closedNew != closed_[facei])
        {
            if (maxFlips_ > 0 && nFlips_[facei] >= maxFlips_)
            {
                wNew[facei] = w_[facei];
                continue;
            }

            nFlips_[facei]++;
            closed_[facei] = closedNew;
        }
    }

    // Relaxation
    w_ = relax_*wNew + (1.0 - relax_)*w_;

    // Set value for normal component
    // NOTE: For w_>0 the patch must be equivalent to fixed gradient
    // thus the internalField is added at the evaluate and snGrad stage
    // Target displacement of the closed state (total, or incremental)
    vectorField target(planePoint_ - Cf);

    if(internalField().name() == "DD")
    {
        const fvPatchVectorField& Doldf =
        db().lookupObject<volVectorField>("D").oldTime().boundaryField()[patch().index()];

        target -= Doldf;
    }

    const vectorField freePart = smallStrainIncUpdated ?
        vectorField(-Rp*(n & sigmaExp) + Rp*deltaTraction) :
        vectorField(-Rp*(n & sigmaExp) + Rp*totalTraction_);

    refValue() = (1 - w_)*target + w_*freePart;

    updateStatistics(Cf, contactWeight);

    // Set gradient for tangent component
    refGrad() = smallStrainIncUpdated ?
    (w_*deltaTraction - (n & sigmaExp)) / twoMuLambda :
    (w_*totalTraction_ - (n & sigmaExp)) / twoMuLambda;

    solidDirectionMixedFvPatchVectorField::updateCoeffs();
}


// Write
void unilateralContactFvPatchVectorField::write(Ostream& os) const
{
    solidDirectionMixedFvPatchVectorField::write(os);
    
#ifdef OPENFOAMFOUNDATION  
    writeEntry<scalarField>(os, "pressure", pressure_);
#elif OPENFOAMESI
    pressure_.writeEntry( "pressure", os);
#endif

#ifdef OPENFOAMFOUNDATION  
    writeEntry<vectorField>(os, "traction", traction_);
#elif OPENFOAMESI
    traction_.writeEntry( "traction", os);
#endif 


#ifdef OPENFOAMFOUNDATION  
    writeEntry<vectorField>(os, "totalTraction", totalTraction_);
#elif OPENFOAMESI
    totalTraction_.writeEntry( "totalTraction", os);
#endif 

#ifdef OPENFOAMFOUNDATION 

    writeEntryIfDifferent<scalar>(os, "relax", 1, relax_);
    writeEntryIfDifferent<scalar>(os, "contactRelRampWidth", SMALL, contactRelRampWidth_);
    writeEntryIfDifferent<scalar>(os, "contactRelOffset", defaultContactRelOffset, contactRelOffset_);
    writeEntry<vector>(os, "planePoint", planePoint_);
    writeEntry<vector>(os, "planeNormal", planeNormal_);
    writeEntry(os, "weights", w_);

#elif OPENFOAMESI

    os.writeEntryIfDifferent<scalar>("relax", 1, relax_);
    os.writeEntryIfDifferent<scalar>("contactRelRampWidth", SMALL, contactRelRampWidth_);
    os.writeEntryIfDifferent<scalar>("contactRelOffset", defaultContactRelOffset, contactRelOffset_);
    os.writeEntry("planePoint", planePoint_);
    os.writeEntry("planeNormal", planeNormal_);
    w_.writeEntry("weights", os);

#endif

    if (mag(penaltyScaleFactor_ - 1) > 0)
    {
        os.writeKeyword("penaltyScaleFactor")
            << penaltyScaleFactor_ << token::END_STATEMENT << nl;
    }

    if (tolerance_ > 0)
    {
        os.writeKeyword("tolerance") << tolerance_ << token::END_STATEMENT << nl;
    }

    if (!gasOnClosedFaces_)
    {
        os.writeKeyword("gasOnClosedFaces")
            << "false" << token::END_STATEMENT << nl;
    }

    if (gapPressureSet_ || gapPressure_)
    {
        os.writeKeyword("gapPressure")
            << word(gapPressure_ ? "true" : "false")
            << token::END_STATEMENT << nl;
    }

    if (maxFlips_ > 0)
    {
        os.writeKeyword("maxFlips") << maxFlips_ << token::END_STATEMENT << nl;
    }

    if (keepOneClosed_)
    {
        os.writeKeyword("keepOneClosed") << "true" << token::END_STATEMENT << nl;
    }

    if (!report_)
    {
        os.writeKeyword("report") << "false" << token::END_STATEMENT << nl;
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

makePatchTypeField
(
    fvPatchVectorField,
    unilateralContactFvPatchVectorField
);


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
