/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2506                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2025 OpenCFD Ltd.          |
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

#include "conditionalCyclicAMIFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "primitiveMeshTools.H"
#include "processorPolyPatch.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::conditionalCyclicAMIFvPatchVectorField::conditionalCyclicAMIFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    discontinuousCyclicAMIFvPatchField<vector>(p, iF),
    scalingFactors_(p.size(),1),
    sigma_(p.size(),0),
    fluxCorrectionFactors_(p.size(),1),
    connectedPatches_(0),
    correctFluxAndAreas_(false),
    underRelaxation_(1)
{}


Foam::conditionalCyclicAMIFvPatchVectorField::conditionalCyclicAMIFvPatchVectorField
(
    const conditionalCyclicAMIFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    discontinuousCyclicAMIFvPatchField<vector>(ptf, p, iF, mapper),
    scalingFactors_(ptf.scalingFactors_, mapper),
    sigma_(ptf.sigma_, mapper),
    fluxCorrectionFactors_(ptf.fluxCorrectionFactors_, mapper),
    connectedPatches_(ptf.connectedPatches_),
    correctFluxAndAreas_(ptf.correctFluxAndAreas_),
    underRelaxation_(ptf.underRelaxation_)
{}


Foam::conditionalCyclicAMIFvPatchVectorField::conditionalCyclicAMIFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    discontinuousCyclicAMIFvPatchField<vector>(p, iF, dict),
    scalingFactors_(p.size(),1),
    sigma_(p.size(),0),
    fluxCorrectionFactors_(p.size(),1),
    connectedPatches_(dict.getOrDefault<wordList>("connectedPatches", wordList(0))),
    correctFluxAndAreas_(dict.getOrDefault<bool>("correctFluxAndAreas", false)),
    underRelaxation_(dict.getOrDefault<scalar>("underRelaxation", 1))
{

    scalingFactors_.assign("scalingFactors", dict, p.size(), IOobjectOption::LAZY_READ);
    sigma_.assign("sigma", dict, p.size(), IOobjectOption::LAZY_READ);
    fluxCorrectionFactors_.assign("fluxCorrectionFactors", dict, p.size(), IOobjectOption::LAZY_READ);

    // The branch fluxes and the flux factor of a T-junction are face values
    // of patches that the code pairs face by face: one face only. Not
    // checked in a processor case read by a serial utility (reconstructPar),
    // where the patch is not coupled and its size is that of one processor.
    if
    (
        this->discontinuousCyclicAMIPatch().coupled()
     && (connectedPatches_.size() || correctFluxAndAreas_)
     && returnReduce(p.size(), sumOp<label>()) != 1
    )
    {
        FatalIOErrorInFunction(dict)
            << "Patch " << p.name() << " of field "
            << this->internalField().name() << ": a T-junction patch"
            << " (connectedPatches or correctFluxAndAreas) must have one"
            << " face; it has " << returnReduce(p.size(), sumOp<label>())
            << exit(FatalIOError);
    }


    if(correctFluxAndAreas_)
    {
        scalar nBranch = connectedPatches_.size()+1;

        // The centre and volume of the cells next to the patch are corrected
        // below, after the mesh is built: a processor on the other side of a
        // face of these cells would keep the uncorrected geometry
        if (Pstream::parRun())
        {
            const polyMesh& mesh = this->patch().boundaryMesh().mesh();
            const polyBoundaryMesh& pbm = mesh.boundaryMesh();

            label nProcessorFaces = 0;

            for (const label celli : this->patch().faceCells())
            {
                for (const label facei : mesh.cells()[celli])
                {
                    if
                    (
                        !mesh.isInternalFace(facei)
                     && isA<processorPolyPatch>(pbm[pbm.whichPatch(facei)])
                    )
                    {
                        ++nProcessorFaces;
                    }
                }
            }

            reduce(nProcessorFaces, sumOp<label>());

            if (nProcessorFaces)
            {
                FatalIOErrorInFunction(dict)
                    << "Patch " << p.name() << " (correctFluxAndAreas): "
                    << nProcessorFaces << " faces of the cells next to it are"
                    << " on processor boundaries. The geometry of these cells"
                    << " is corrected after the mesh is built and the other"
                    << " processor would not see it: decompose so that each"
                    << " cell next to a correctFluxAndAreas patch is on the"
                    << " same processor as all its neighbours (for instance"
                    << " with a manual decomposition), or run in serial"
                    << exit(FatalIOError);
            }
        }

        // Rescale polypatch areas

        discontinuousCyclicAMIPolyPatch& discPP = 
            const_cast<discontinuousCyclicAMIPolyPatch&>
            (
                this->discontinuousCyclicAMIPatch().cyclicAMIPatch()
            );

        vectorField::subField Sf = discPP.faceAreas();
        forAll(Sf, facei)
        {
            Sf[facei] = Sf[facei] / nBranch;
        }

        discPP.areaFraction(1/nBranch);

        const polyMesh& mesh = this->patch().boundaryMesh().mesh();


        primitiveMeshTools::updateCellCentresAndVols
        (
            mesh,
            mesh.faceCentres(),
            mesh.faceAreas(),                      
            uniqueSort(discPP.faceCells()), 
            mesh.cells(),
            const_cast<vectorField&>(mesh.cellCentres()),
            const_cast<scalarField&>(mesh.cellVolumes())
        );

        // // Also modify fvPatch areas

        const discontinuousCyclicAMIFvPatch& discFVP = 
        (
            this->discontinuousCyclicAMIPatch()
        );

        const_cast<vectorField&>(discFVP.Sf()) = discFVP.patch().faceAreas();
        const_cast<vectorField&>(discFVP.Cf()) = discFVP.patch().faceCentres();
        const_cast<scalarField&>(discFVP.magSf()) = mag(discFVP.patch().faceAreas());


        this->patch().boundaryMesh().mesh().V().write();

        // The interpolation weights and delta coefficients may have been
        // computed with the geometry before the correction (by the fields
        // read before this one); compute them again from the corrected one
        const_cast<fvMesh&>(this->patch().boundaryMesh().mesh())
            .surfaceInterpolation::movePoints();
    }
}


Foam::conditionalCyclicAMIFvPatchVectorField::conditionalCyclicAMIFvPatchVectorField
(
    const conditionalCyclicAMIFvPatchVectorField& ptf
)
:
    discontinuousCyclicAMIFvPatchField<vector>(ptf),
    scalingFactors_(ptf.scalingFactors_),
    sigma_(ptf.sigma_),
    fluxCorrectionFactors_(ptf.fluxCorrectionFactors_),
    connectedPatches_(ptf.connectedPatches_),
    correctFluxAndAreas_(ptf.correctFluxAndAreas_),
    underRelaxation_(ptf.underRelaxation_)
{}


Foam::conditionalCyclicAMIFvPatchVectorField::conditionalCyclicAMIFvPatchVectorField
(
    const conditionalCyclicAMIFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    discontinuousCyclicAMIFvPatchField<vector>(ptf, iF),
    scalingFactors_(ptf.scalingFactors_),
    sigma_(ptf.sigma_),
    fluxCorrectionFactors_(ptf.fluxCorrectionFactors_),
    connectedPatches_(ptf.connectedPatches_),
    correctFluxAndAreas_(ptf.correctFluxAndAreas_),
    underRelaxation_(ptf.underRelaxation_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::conditionalCyclicAMIFvPatchVectorField::updateCoeffs()
{
    
    scalar nBranch = connectedPatches_.size()+1;

    // Update jump to account for differences in velocity

    const conditionalCyclicAMIFvPatchVectorField& nbrPatch =
            refCast<const conditionalCyclicAMIFvPatchVectorField>
            (
                this->neighbourPatchField()
            );

    // Through the AMI, so that the two sides may be on different processors
    scalingFactors_ =
        this->discontinuousCyclicAMIPatch().interpolate
        (
            nbrPatch.massConservationCoeffs()
        )/massConservationCoeffs();

    
    // Now also compute Sigma

    if(connectedPatches_.size()>0)
    {

        // Get patch index from name
        labelList connectedPatchIndeces(connectedPatches_.size());

        forAll(connectedPatches_, i)
        {
            connectedPatchIndeces[i] = this->patch().boundaryMesh().findPatchID(connectedPatches_[i]);
            if(connectedPatchIndeces[i] == -1)
            {
                FatalErrorInFunction
                    << "Cannot find patch " << connectedPatches_[i] << " in mesh "
                    <<this->patch().boundaryMesh().mesh().name() << exit(FatalError);
            } 
        }

        scalarField restOfFlux(this->size(),0);

        forAll(connectedPatchIndeces, i) // sum of fluxes in all directions except the neighb patch
        {
            restOfFlux += mappedFlux(connectedPatchIndeces[i]);
        }

        const scalarField nbrFlux
        (
            mappedFlux(this->discontinuousCyclicAMIPatch().neighbPatchID())
        );


        if(correctFluxAndAreas_)
        {
            fluxCorrectionFactors_ = -nbrFlux/(nbrFlux+restOfFlux+VSMALL);
        }

        sigma_ = underRelaxation_*restOfFlux/massConservationCoeffs() + (1-underRelaxation_)*sigma_;

    }
}

Foam::scalarField
Foam::conditionalCyclicAMIFvPatchVectorField::massConservationCoeffs() const
{
    const scalarField& rho=
        this->patch().lookupPatchField<volScalarField, scalar>("thermo:rho");

    scalarField area(this->size(), gSum(this->patch().magSf()));

    if(correctFluxAndAreas_)
    {
        scalar nBranch = connectedPatches_.size()+1;
        area*=nBranch;
    }

    const scalarField& alpha =
        this->patch().lookupPatchField<volScalarField, scalar>("alpha");
    

    return (alpha*rho*area);
}

namespace Foam
{
    //- Whether two patches are duplicates: faces of the same cells, in the
    //  same order, on every processor (and at least one face)
    static bool sameCells(const fvPatch& a, const fvPatch& b)
    {
        bool same = (a.size() == b.size());

        if (same)
        {
            forAll(a.faceCells(), i)
            {
                if (a.faceCells()[i] != b.faceCells()[i])
                {
                    same = false;
                    break;
                }
            }
        }

        return
            returnReduceAnd(same)
         && returnReduce(a.size(), sumOp<label>()) > 0;
    }
}


Foam::tmp<Foam::scalarField>
Foam::conditionalCyclicAMIFvPatchVectorField::mappedFlux
(
    const label patchi
) const
{
    const surfaceScalarField& flux =
        this->db().lookupObject<surfaceScalarField>("alphaRhoPhi");

    const discontinuousCyclicAMIFvPatch& jp =
        this->discontinuousCyclicAMIPatch();

    if (patchi == jp.neighbPatchID())
    {
        return jp.interpolate(flux.boundaryField()[patchi]);
    }

    const fvPatch& cp = this->patch().boundaryMesh()[patchi];

    if (!isA<discontinuousCyclicAMIFvPatch>(cp))
    {
        FatalErrorInFunction
            << "Connected patch " << cp.name() << " of patch "
            << jp.name() << " is not a discontinuousCyclicAMI patch"
            << exit(FatalError);
    }

    // The flux of the connected patch on the faces of its neighbour, which
    // is a duplicate either of this patch (the side of the junction with
    // the duplicated faces) or of the neighbour of this patch (the other
    // branches)
    const discontinuousCyclicAMIFvPatch& dp =
        refCast<const discontinuousCyclicAMIFvPatch>(cp).neighbPatch();

    tmp<scalarField> tonD(dp.interpolate(flux.boundaryField()[patchi]));

    // Decided on global data only, so that all processors take the same
    // branch (the interpolations are collective)
    const bool duplicateOfThis = sameCells(dp, jp);
    const bool duplicateOfNbr = sameCells(dp, jp.neighbPatch());

    if (!duplicateOfThis && !duplicateOfNbr)
    {
        FatalErrorInFunction
            << "Connected patch " << cp.name() << " of patch " << jp.name()
            << ": its neighbour " << dp.name() << " holds the faces neither"
            << " of " << jp.name() << " nor of " << jp.neighbPatch().name()
            << exit(FatalError);
    }

    const label expectedSize =
        duplicateOfThis ? this->size() : jp.neighbPatch().size();

    if (tonD().size() != expectedSize)
    {
        FatalErrorInFunction
            << "Connected patch " << cp.name() << " of patch " << jp.name()
            << ": its neighbour " << dp.name() << " has " << tonD().size()
            << " faces on this processor instead of " << expectedSize
            << exit(FatalError);
    }

    if (duplicateOfThis)
    {
        return tonD;
    }

    return jp.interpolate(tonD());
}


Foam::scalarField
Foam::conditionalCyclicAMIFvPatchVectorField::fluxCorrectionFactors() const
{
    if(correctFluxAndAreas_)
    {
        scalar nBranch = connectedPatches_.size()+1;

        scalarField restOfFlux = sigma_*massConservationCoeffs();

        const scalarField nbrFlux
        (
            mappedFlux(this->discontinuousCyclicAMIPatch().neighbPatchID())
        );
        return  (nBranch*nbrFlux/(nbrFlux+restOfFlux+VSMALL));
    }
    else
    {
        return scalarField(this->size(),1);
    }
}


Foam::tmp<Foam::Field<Foam::vector>>
Foam::conditionalCyclicAMIFvPatchVectorField::getNeighbourField
(
    const UList<vector>& internalData
) const
{
    // By pass polyPatch to get nbrId. Instead use discontinuousCyclicAMIFvPatch virtual
    // neighbPatch()
    const auto& neighbPatch = this->discontinuousCyclicAMIPatch().neighbPatch();
    const labelUList& nbrFaceCells = neighbPatch.faceCells();

    Field<vector> pnf(internalData, nbrFaceCells);
    Field<vector> defaultValues;

    if (this->discontinuousCyclicAMIPatch().applyLowWeightCorrection())
    {
        defaultValues = Field<vector>(internalData, this->discontinuousCyclicAMIPatch().faceCells());
    }

    tmp<Field<vector>> tpnf = this->discontinuousCyclicAMIPatch().interpolate(pnf, defaultValues);

    if (doTransform())
    {
        transform(tpnf.ref(), forwardT(), tpnf());
    }

    tpnf = tpnf*scalingFactors_; //correct by scaling factors
    tpnf = tpnf - sigma_*this->patch().nf();
    return tpnf;
}



void Foam::conditionalCyclicAMIFvPatchVectorField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    discontinuousCyclicAMIFvPatchField<vector>::autoMap(m);
    scalingFactors_.autoMap(m);
    sigma_.autoMap(m);
    fluxCorrectionFactors_.autoMap(m);
}


void Foam::conditionalCyclicAMIFvPatchVectorField::rmap
(
    const fvPatchField<vector>& ptf,
    const labelList& addr
)
{
    discontinuousCyclicAMIFvPatchField<vector>::rmap(ptf, addr);

    const conditionalCyclicAMIFvPatchVectorField& tiptf =
        refCast<const conditionalCyclicAMIFvPatchVectorField>(ptf);
    scalingFactors_.rmap(tiptf.scalingFactors_, addr);
    sigma_.rmap(tiptf.sigma_, addr);
    fluxCorrectionFactors_.rmap(tiptf.fluxCorrectionFactors_, addr);
}


void Foam::conditionalCyclicAMIFvPatchVectorField::write(Ostream& os) const
{
    fvPatchField<vector>::write(os);
    scalingFactors_.writeEntry("scalingFactors", os);
    sigma_.writeEntry("sigma", os);
    fluxCorrectionFactors_.writeEntry("fluxCorrectionFactors", os);
    os.writeEntry("correctFluxAndAreas", correctFluxAndAreas_);
    connectedPatches_.writeEntry("connectedPatches", os);
    os.writeEntry("underRelaxation", underRelaxation_);
    
    fvPatchField<vector>::writeValueEntry(os);
}




namespace Foam 
{ 
    makePatchTypeField(fvPatchVectorField, conditionalCyclicAMIFvPatchVectorField); 
}

// ************************************************************************* //
