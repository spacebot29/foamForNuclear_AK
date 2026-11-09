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

#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "thinConductiveWallFvPatchField.H"
#include "surfaceFields.H"
#include "fvMatrices.H"
#include "cyclicPolyPatch.H"
#include "processorPolyPatch.H"
#include "syncTools.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::thinConductiveWallFvPatchField::thinConductiveWallFvPatchField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fvPatchField<scalar>(p, iF),
    refValue_(p.size(), Zero),
    refGrad_(p.size()),
    valueFraction_(p.size(), Zero),
    cwall_(p.size()),
    maxUncoupledFraction_(0),
    emfGrad_(p.size(), Zero),
    timeIndex0_(iF.time().timeIndex())
{}


Foam::thinConductiveWallFvPatchField::thinConductiveWallFvPatchField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const Foam::zero
)
:
    fvPatchField<scalar>(p, iF),
    refValue_(p.size(), Zero),
    refGrad_(p.size()),
    valueFraction_(p.size(), Zero),
    cwall_(p.size()),
    maxUncoupledFraction_(0),
    emfGrad_(p.size(), Zero),
    timeIndex0_(iF.time().timeIndex())
{}


Foam::thinConductiveWallFvPatchField::thinConductiveWallFvPatchField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fvPatchField<scalar>(p, iF, dict, IOobjectOption::NO_READ),
    refValue_(p.size(), Zero),
    // Restart: the wall-normal gradient written by write() gives the
    // boundary value until the first potential solve
    refGrad_
    (
        dict.found("refGradient")
      ? scalarField("refGradient", dict, p.size())
      : scalarField(p.size(), Zero)
    ),
    valueFraction_(p.size(), Zero),
    cwall_(
        dict.found("cwall")
        ? scalarField("cwall", dict, p.size())
        : scalarField(p.size(), dict.get<scalar>("sigma_w") * dict.get<scalar>("t"))
    ),
    maxUncoupledFraction_
    (
        dict.getOrDefault<scalar>("maxUncoupledFraction", 0)
    ),
    emfGrad_(p.size(), Zero),
    timeIndex0_(iF.time().timeIndex())
{
    if (gMin(cwall_) < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Negative wall conductance cwall on patch " << p.name()
            << ". Use cwall >= 0; cwall 0 gives an insulating wall."
            << exit(FatalIOError);
    }

    if (maxUncoupledFraction_ < 0 || maxUncoupledFraction_ >= 1)
    {
        FatalIOErrorInFunction(dict)
            << "maxUncoupledFraction on patch " << p.name() << " must be in"
            << " [0, 1), not " << maxUncoupledFraction_
            << exit(FatalIOError);
    }

    evaluate();
}


Foam::thinConductiveWallFvPatchField::thinConductiveWallFvPatchField
(
    const thinConductiveWallFvPatchField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fvPatchField<scalar>(ptf, p, iF, mapper),
    refValue_(ptf.refValue_, mapper),
    refGrad_(ptf.refGrad_, mapper),
    valueFraction_(ptf.valueFraction_, mapper),
    cwall_(ptf.cwall_, mapper),
    maxUncoupledFraction_(ptf.maxUncoupledFraction_),
    emfGrad_(ptf.emfGrad_, mapper),
    timeIndex0_(ptf.timeIndex0_)
{
    if (notNull(iF) && mapper.hasUnmapped())
    {
        WarningInFunction
            << "On field " << iF.name() << " patch " << p.name()
            << " patchField " << this->type()
            << " : mapper does not map all values." << nl
            << "    To avoid this warning fully specify the mapping in derived"
            << " patch fields." << endl;
    }
}


Foam::thinConductiveWallFvPatchField::thinConductiveWallFvPatchField
(
    const thinConductiveWallFvPatchField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fvPatchField<scalar>(ptf, iF),
    refValue_(ptf.refValue_),
    refGrad_(ptf.refGrad_),
    valueFraction_(ptf.valueFraction_),
    cwall_(ptf.cwall_),
    maxUncoupledFraction_(ptf.maxUncoupledFraction_),
    emfGrad_(ptf.emfGrad_),
    timeIndex0_(ptf.timeIndex0_)
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::thinConductiveWallFvPatchField::buildCouplings() const
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const polyBoundaryMesh& pbm = mesh.boundaryMesh();
    const polyPatch& pp = patch().patch();
    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();
    const labelUList& faceCells = pp.faceCells();
    const edgeList& edges = pp.edges();
    const labelListList& edgeFaces = pp.edgeFaces();
    const pointField& localPoints = pp.localPoints();
    const vectorField& Cf = pp.faceCentres();
    const labelList& meshEdges = pp.meshEdges();
    const labelListList& meshEdgeFaces = mesh.edgeFaces();

    // The potential, for the conditions of the other patches
    const volScalarField& vf =
        db().lookupObject<volScalarField>(internalField().name());

    const tmp<scalarField> tSigmaW(wallConductance());
    const scalarField& SigmaW = tSigmaW();

    DynamicList<label> face0(edges.size());
    DynamicList<label> face1(edges.size());
    DynamicList<label> meshFace(edges.size());
    DynamicList<scalar> lByD(edges.size());

    DynamicList<label> cWall;
    DynamicList<label> cPatch;
    DynamicList<label> cFace;
    DynamicList<scalar> cLength;

    DynamicList<label> bWall;
    DynamicList<label> bPatch;
    DynamicList<label> bFace;
    DynamicList<scalar> bLbyD;

    // Edges between different wall cells: their length, and the number and
    // length of those whose wall cells share no face (maxUncoupledFraction)
    scalar lBetween = 0;
    label nUncoupled = 0;
    scalar lUncoupled = 0;

    forAll(edges, edgei)
    {
        const labelList& eFaces = edgeFaces[edgei];
        const labelList& mFaces = meshEdgeFaces[meshEdges[edgei]];

        if (eFaces.size() == 2)
        {
            const label f = eFaces[0];
            const label g = eFaces[1];
            const label P = faceCells[f];
            const label Q = faceCells[g];

            // Two wall faces of one cell (a corner): one potential, no
            // conductance between them
            if (P == Q)
            {
                continue;
            }

            // The mesh face between the two wall cells, through the edge
            label F = -1;
            for (const label facei : mFaces)
            {
                if
                (
                    mesh.isInternalFace(facei)
                 && (
                        (own[facei] == P && nei[facei] == Q)
                     || (own[facei] == Q && nei[facei] == P)
                    )
                )
                {
                    F = facei;
                    break;
                }
            }

            lBetween += edges[edgei].mag(localPoints);

            if (F < 0)
            {
                if (maxUncoupledFraction_ <= 0)
                {
                    FatalErrorInFunction
                        << "Patch " << patch().name() << ": the wall cells "
                        << P << " and " << Q << " of the neighbouring faces "
                        << f << " and " << g << " share no face (a convex"
                        << " corner of the wall, or e.g. tetrahedral wall"
                        << " cells). The wall current flows between wall"
                        << " cells through their common face: use hexahedral"
                        << " or prism cells next to the thin wall; convex"
                        << " corners are not implemented. If only a few such"
                        << " edges remain (e.g. kinks of a snapped surface),"
                        << " maxUncoupledFraction lets the run continue"
                        << " without the wall conductance across them."
                        << exit(FatalError);
                }

                // No wall conductance across this edge
                ++nUncoupled;
                lUncoupled += edges[edgei].mag(localPoints);
                continue;
            }

            face0.append(f);
            face1.append(g);
            meshFace.append(F);
            lByD.append(edges[edgei].mag(localPoints)/mag(Cf[g] - Cf[f]));
        }
        else if (eFaces.size() == 1)
        {
            // An edge of the patch boundary: the wall ends there, unless
            // the edge lies on a coupled face of the wall cell (the wall
            // continues on the other side), on another thin wall or on a
            // face of fixed potential
            const label f = eFaces[0];
            const label P = faceCells[f];

            for (const label facei : mFaces)
            {
                if (mesh.isInternalFace(facei))
                {
                    continue;
                }

                const label patchi = pbm.whichPatch(facei);
                if (patchi == patch().index())
                {
                    continue;
                }

                const polyPatch& opp = pbm[patchi];
                const fvPatchScalarField& opf = vf.boundaryField()[patchi];
                const label oFacei = facei - opp.start();

                if (opp.coupled())
                {
                    if (own[facei] != P)
                    {
                        continue;
                    }

                    if
                    (
                        !isA<processorPolyPatch>(opp)
                     && !isA<cyclicPolyPatch>(opp)
                    )
                    {
                        FatalErrorInFunction
                            << "Patch " << patch().name() << " continues"
                            << " across the coupled patch " << opp.name()
                            << " of type " << opp.type() << ": only"
                            << " processor and cyclic patches are supported"
                            << exit(FatalError);
                    }

                    // A periodic direction one cell long maps the wall cell
                    // onto itself: no conductance
                    if
                    (
                        isA<cyclicPolyPatch>(opp)
                     && refCast<const cyclicPolyPatch>(opp).neighbPatch()
                       .faceCells()[oFacei] == P
                    )
                    {
                        continue;
                    }

                    cWall.append(f);
                    cPatch.append(patchi);
                    cFace.append(oFacei);
                    cLength.append(edges[edgei].mag(localPoints));
                }
                else if (isA<thinConductiveWallFvPatchField>(opf))
                {
                    // A corner of the wall cell: the two walls share its
                    // potential, no conductance between them (onePhaseMHD
                    // checks such corners at start-up)
                    if (own[facei] == P)
                    {
                        continue;
                    }

                    // The wall continues on another thin-wall patch, with
                    // another wall cell: not implemented, unless one of the
                    // two faces is insulating
                    const thinConductiveWallFvPatchField& otw =
                        refCast<const thinConductiveWallFvPatchField>(opf);

                    if
                    (
                        SigmaW[f] > 0
                     && (
                            isType<thinConductiveWallFvPatchField>(opf)
                          ? otw.cwall()[oFacei] > 0
                          : otw.wallConductance()()[oFacei] > 0
                        )
                    )
                    {
                        FatalErrorInFunction
                            << "Patch " << patch().name() << " continues on"
                            << " the thin-wall patch " << opp.name()
                            << " (wall cells " << P << " and " << own[facei]
                            << "): the wall current between two thin-wall"
                            << " patches is not implemented. Use one patch;"
                            << " cwall can be nonuniform."
                            << exit(FatalError);
                    }
                }
                else if (opf.fixesValue() && SigmaW[f] > 0)
                {
                    if (own[facei] != P)
                    {
                        FatalErrorInFunction
                            << "Patch " << patch().name() << " continues on"
                            << " the patch " << opp.name() << " of fixed"
                            << " potential (" << opf.type() << "), with"
                            << " another wall cell: not implemented. A thin"
                            << " wall can end on a fixed-potential face of"
                            << " its own wall cell (e.g. a plane of"
                            << " antisymmetry normal to the wall)."
                            << exit(FatalError);
                    }

                    // The wall ends on a face of fixed potential of its wall
                    // cell (e.g. a plane of antisymmetry): the wall current
                    // flows to its boundary value, over the distance from
                    // the face centre to the edge
                    const edge& e = edges[edgei];
                    const vector eHat = e.unitVec(localPoints);
                    vector r = Cf[f] - localPoints[e.start()];
                    r -= (r & eHat)*eHat;

                    bWall.append(f);
                    bPatch.append(patchi);
                    bFace.append(oFacei);
                    bLbyD.append(e.mag(localPoints)/mag(r));
                }
                // Other conditions (zeroGradient, symmetry): the wall ends
                // there, and no current crosses the edge
            }
        }
        else
        {
            FatalErrorInFunction
                << "Patch " << patch().name() << ": edge " << edgei
                << " has " << eFaces.size() << " faces (non-manifold)"
                << exit(FatalError);
        }
    }

    if (maxUncoupledFraction_ > 0)
    {
        // Totals over all the processors (every processor builds the
        // couplings of the patch at the same time)
        reduce(nUncoupled, sumOp<label>());
        reduce(lUncoupled, sumOp<scalar>());
        reduce(lBetween, sumOp<scalar>());

        const scalar fraction = lUncoupled/max(lBetween, VSMALL);

        if (fraction > maxUncoupledFraction_)
        {
            FatalErrorInFunction
                << "Patch " << patch().name() << ": " << nUncoupled
                << " edges between wall faces whose wall cells share no face,"
                << " " << lUncoupled << " m long: " << fraction << " of the"
                << " length of the edges between wall cells, more than"
                << " maxUncoupledFraction " << maxUncoupledFraction_
                << ". Use hexahedral or prism cells next to the thin wall."
                << exit(FatalError);
        }

        if (nUncoupled > 0)
        {
            Info<< "thinConductiveWall: patch " << patch().name() << ": "
                << nUncoupled << " edges (" << lUncoupled << " m, " << fraction
                << " of the edges between wall cells) between wall faces"
                << " whose wall cells share no face: no wall conductance"
                << " across them (maxUncoupledFraction "
                << maxUncoupledFraction_ << ")" << endl;
        }
    }

    couplingFace0_.transfer(face0);
    couplingFace1_.transfer(face1);
    couplingMeshFace_.transfer(meshFace);
    couplingLbyD_.transfer(lByD);

    cplWallFace_.transfer(cWall);
    cplPatch_.transfer(cPatch);
    cplFace_.transfer(cFace);

    bndWallFace_.transfer(bWall);
    bndPatch_.transfer(bPatch);
    bndFace_.transfer(bFace);
    bndLbyD_.transfer(bLbyD);

    // Across coupled patches: the centre of the wall face on the other side
    // (transformed for cyclics). A pair without a wall face on the other
    // side (the wall ends there) is dropped
    const label nInt = mesh.nInternalFaces();
    pointField nbrCf(mesh.nBoundaryFaces(), point::max);
    scalarField nbrMark(mesh.nBoundaryFaces(), Zero);
    forAll(cplWallFace_, i)
    {
        const label bFacei = pbm[cplPatch_[i]].start() + cplFace_[i] - nInt;
        nbrCf[bFacei] = Cf[cplWallFace_[i]];
        nbrMark[bFacei] = 1;
    }
    syncTools::swapBoundaryFacePositions(mesh, nbrCf);
    syncTools::swapBoundaryFaceList(mesh, nbrMark);

    label n = 0;
    cplLbyD_.setSize(cplWallFace_.size());
    forAll(cplWallFace_, i)
    {
        const label bFacei = pbm[cplPatch_[i]].start() + cplFace_[i] - nInt;
        if (nbrMark[bFacei] > 0)
        {
            cplWallFace_[n] = cplWallFace_[i];
            cplPatch_[n] = cplPatch_[i];
            cplFace_[n] = cplFace_[i];
            cplLbyD_[n] =
                cLength[i]/mag(nbrCf[bFacei] - Cf[cplWallFace_[i]]);
            ++n;
        }
    }
    cplWallFace_.setSize(n);
    cplPatch_.setSize(n);
    cplFace_.setSize(n);
    cplLbyD_.setSize(n);

    couplingsBuilt_ = true;
}


Foam::tmp<Foam::scalarField>
Foam::thinConductiveWallFvPatchField::swapToPairs
(
    const scalarField& wallValues
) const
{
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const polyBoundaryMesh& pbm = mesh.boundaryMesh();
    const label nInt = mesh.nInternalFaces();

    scalarField bf(mesh.nBoundaryFaces(), -1);
    forAll(cplWallFace_, i)
    {
        bf[pbm[cplPatch_[i]].start() + cplFace_[i] - nInt] =
            wallValues[cplWallFace_[i]];
    }
    syncTools::swapBoundaryFaceList(mesh, bf);

    tmp<scalarField> tnbr(new scalarField(cplWallFace_.size()));
    scalarField& nbr = tnbr.ref();
    forAll(cplWallFace_, i)
    {
        nbr[i] = bf[pbm[cplPatch_[i]].start() + cplFace_[i] - nInt];
    }
    return tnbr;
}


void Foam::thinConductiveWallFvPatchField::updateConductances() const
{
    if (!couplingsBuilt_)
    {
        buildCouplings();
    }

    const tmp<scalarField> tSigmaW(wallConductance());
    const scalarField& SigmaW = tSigmaW();

    // The wall elements of the two faces in series (harmonic mean), times
    // l/d. The wall potential is that of the wall cell: on meshes that
    // resolve the Hartmann layer, the current between the cell centre and
    // the wall meets a negligible resistance
    auto pairConductance = []
    (
        const scalar Sf,
        const scalar Sg,
        const scalar lByD
    )
    {
        return (Sf > 0 && Sg > 0) ? 2*Sf*Sg/(Sf + Sg)*lByD : 0;
    };

    couplingG_.setSize(couplingFace0_.size());
    forAll(couplingG_, i)
    {
        couplingG_[i] =
            pairConductance
            (
                SigmaW[couplingFace0_[i]],
                SigmaW[couplingFace1_[i]],
                couplingLbyD_[i]
            );
    }

    // Across coupled patches: the wall face on the other side
    const tmp<scalarField> tNbrSigmaW(swapToPairs(SigmaW));

    cplG_.setSize(cplWallFace_.size());
    forAll(cplG_, i)
    {
        cplG_[i] =
            pairConductance
            (
                SigmaW[cplWallFace_[i]], tNbrSigmaW()[i], cplLbyD_[i]
            );
    }

    // To faces of fixed potential: the wall element from its centre to the
    // edge
    bndG_.setSize(bndWallFace_.size());
    forAll(bndG_, i)
    {
        bndG_[i] = SigmaW[bndWallFace_[i]]*bndLbyD_[i];
    }
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

Foam::tmp<Foam::scalarField>
Foam::thinConductiveWallFvPatchField::wallConductance() const
{
    return cwall_;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::thinConductiveWallFvPatchField::updateCoeffs()
{
    if (updated()) return;

    if (!this->db().foundObject<surfaceVectorField>("UxBf"))
    {
        // Utilities (e.g. decomposePar, foamToVTK) read the field without the
        // MHD solver and without advancing the time index: keep the stored
        // gradient. Once time has advanced since the field was read, the
        // missing field means that the solver does not support the condition.
        if
        (
            !warnedNoUxBf_
         && this->db().time().timeIndex() > timeIndex0_
        )
        {
            WarningInFunction
                << "Field UxBf not found for patch " << patch().name()
                << ": the wall-normal potential gradient is not updated."
                << " This condition needs the onePhaseMHD solver." << endl;
            warnedNoUxBf_ = true;
        }
        return;
    }

    const surfaceVectorField& UxBf =
        db().lookupObject<surfaceVectorField>("UxBf");

    emfGrad_ = UxBf.boundaryField()[patch().index()] & patch().nf();

    valueFraction_ = 0;
    refValue_ = 0;
}


void Foam::thinConductiveWallFvPatchField::manipulateMatrix
(
    fvMatrix<scalar>& matrix
)
{
    updateConductances();

    const labelUList& own = matrix.lduAddr().lowerAddr();
    const labelUList& nei = matrix.lduAddr().upperAddr();
    scalarField& diag = matrix.diag();
    scalarField& upper = matrix.upper();

    // The conductance between the wall cells, on their common face, with
    // the sign convention of the Laplacian (positive off-diagonal)
    forAll(couplingG_, i)
    {
        const label facei = couplingMeshFace_[i];
        const scalar G = couplingG_[i];

        upper[facei] += G;
        if (matrix.asymmetric())
        {
            matrix.lower()[facei] += G;
        }
        diag[own[facei]] -= G;
        diag[nei[facei]] -= G;
    }

    // Across coupled patches: on this side's coupled face, as the Laplacian
    // (internal and boundary coefficients both -G)
    forAll(cplG_, i)
    {
        matrix.internalCoeffs()[cplPatch_[i]][cplFace_[i]] -= cplG_[i];
        matrix.boundaryCoeffs()[cplPatch_[i]][cplFace_[i]] -= cplG_[i];
    }

    // To faces of fixed potential: G (Pot_b - Pot_P) in the wall cell, with
    // Pot_b the boundary value. Kept out of the face fluxes of the matrix
    if (bndG_.size())
    {
        const labelUList& faceCells = patch().faceCells();
        const volScalarField::Boundary& bPot = matrix.psi().boundaryField();
        scalarField& source = matrix.source();

        forAll(bndG_, i)
        {
            const label celli = faceCells[bndWallFace_[i]];
            diag[celli] -= bndG_[i];
            source[celli] -= bndG_[i]*bPot[bndPatch_[i]][bndFace_[i]];
        }
    }

    fvPatchField<scalar>::manipulateMatrix(matrix);
}


void Foam::thinConductiveWallFvPatchField::correctWallCurrent()
{
    if (couplingG_.size() != couplingFace0_.size() || !couplingsBuilt_)
    {
        updateConductances();
    }

    const scalarField& Pot = this->primitiveField();
    const labelUList& faceCells = patch().faceCells();

    // Net wall current from each wall face to its neighbours, i.e. the
    // current from the fluid into the face
    scalarField Iwall(this->size(), Zero);
    forAll(couplingG_, i)
    {
        const label f = couplingFace0_[i];
        const label g = couplingFace1_[i];
        const scalar I =
            couplingG_[i]*(Pot[faceCells[f]] - Pot[faceCells[g]]);
        Iwall[f] += I;
        Iwall[g] -= I;
    }

    if (cplG_.size())
    {
        const volScalarField& vf =
            db().lookupObject<volScalarField>(internalField().name());

        // The potential of the wall cells across the coupled patches
        PtrList<scalarField> nbrPot(vf.boundaryField().size());
        forAll(cplG_, i)
        {
            const label cp = cplPatch_[i];
            if (!nbrPot.set(cp))
            {
                nbrPot.set(cp, vf.boundaryField()[cp].patchNeighbourField().ptr());
            }

            const label f = cplWallFace_[i];
            Iwall[f] += cplG_[i]*(Pot[faceCells[f]] - nbrPot[cp][cplFace_[i]]);
        }
    }

    if (bndG_.size())
    {
        const volScalarField& vf =
            db().lookupObject<volScalarField>(internalField().name());

        // To faces of fixed potential: their boundary value, as in the
        // matrix
        forAll(bndG_, i)
        {
            const label f = bndWallFace_[i];
            Iwall[f] +=
                bndG_[i]
               *(
                    Pot[faceCells[f]]
                  - vf.boundaryField()[bndPatch_[i]][bndFace_[i]]
                );
        }
    }

    const scalarField& sigmaw =
        db().lookupObject<volScalarField>("sigma")
       .boundaryField()[patch().index()];

    refGrad_ = emfGrad_ - Iwall/(sigmaw*patch().magSf());

    // Kept by the evaluation that follows (updateCoeffs() is skipped)
    fvPatchField<scalar>::updateCoeffs();
}


void Foam::thinConductiveWallFvPatchField::correctCurrentFlux
(
    surfaceScalarField& Jflux
) const
{
    if (couplingG_.size() != couplingFace0_.size() || !couplingsBuilt_)
    {
        updateConductances();
    }

    const scalarField& Pot = this->primitiveField();
    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const labelUList& own = mesh.faceOwner();
    const labelUList& nei = mesh.faceNeighbour();

    // The flux of the equation carried the wall path G (Pot_N - Pot_O) on
    // the faces between wall cells: back to the fluid current
    scalarField& Jin = Jflux.primitiveFieldRef();
    forAll(couplingG_, i)
    {
        const label facei = couplingMeshFace_[i];
        Jin[facei] += couplingG_[i]*(Pot[nei[facei]] - Pot[own[facei]]);
    }

    if (cplG_.size())
    {
        const volScalarField& vf =
            db().lookupObject<volScalarField>(internalField().name());
        const labelUList& faceCells = patch().faceCells();

        // The potential of the wall cells across the coupled patches
        PtrList<scalarField> nbrPot(vf.boundaryField().size());
        forAll(cplG_, i)
        {
            const label cp = cplPatch_[i];
            if (!nbrPot.set(cp))
            {
                nbrPot.set(cp, vf.boundaryField()[cp].patchNeighbourField().ptr());
            }

            Jflux.boundaryFieldRef()[cp][cplFace_[i]] +=
                cplG_[i]
               *(nbrPot[cp][cplFace_[i]] - Pot[faceCells[cplWallFace_[i]]]);
        }
    }

    // The wall faces carry the current into the wall. The links to faces of
    // fixed potential act on the wall cell only, outside the face fluxes
    const scalarField& sigmaw =
        db().lookupObject<volScalarField>("sigma")
       .boundaryField()[patch().index()];

    Jflux.boundaryFieldRef()[patch().index()] =
        sigmaw*patch().magSf()*(emfGrad_ - refGrad_);
}


void Foam::thinConductiveWallFvPatchField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    fvPatchField<scalar>::autoMap(m);
    refValue_.autoMap(m);
    refGrad_.autoMap(m);
    valueFraction_.autoMap(m);
    cwall_.autoMap(m);
    emfGrad_.autoMap(m);
    couplingsBuilt_ = false;
}


void Foam::thinConductiveWallFvPatchField::rmap
(
    const fvPatchField<scalar>& ptf,
    const labelList& addr
)
{
    fvPatchField<scalar>::rmap(ptf, addr);

    const thinConductiveWallFvPatchField& mptf =
        refCast<const thinConductiveWallFvPatchField>(ptf);

    refValue_.rmap(mptf.refValue_, addr);
    refGrad_.rmap(mptf.refGrad_, addr);
    valueFraction_.rmap(mptf.valueFraction_, addr);
    cwall_.rmap(mptf.cwall_, addr);
    emfGrad_.rmap(mptf.emfGrad_, addr);
    couplingsBuilt_ = false;
}


void Foam::thinConductiveWallFvPatchField::evaluate(const Pstream::commsTypes)
{

    this->updateCoeffs();

    Field<scalar>::operator=
    (
        lerp
        (
            this->patchInternalField() + refGrad_/this->patch().deltaCoeffs(),
            refValue_,
            valueFraction_
        )
    );

    fvPatchField<scalar>::evaluate();
}



Foam::tmp<Foam::scalarField>
Foam::thinConductiveWallFvPatchField::snGrad() const
{
    return refGrad_;
}


Foam::tmp<Foam::scalarField>
Foam::thinConductiveWallFvPatchField::valueInternalCoeffs
(
    const tmp<scalarField>&
) const
{
    return (1.0 - valueFraction_);
}


Foam::tmp<Foam::scalarField>
Foam::thinConductiveWallFvPatchField::valueBoundaryCoeffs
(
    const tmp<scalarField>&
) const
{
    return lerp
    (
        refGrad_/this->patch().deltaCoeffs(),
        refValue_,
        valueFraction_
    );
}

Foam::tmp<Foam::scalarField>
Foam::thinConductiveWallFvPatchField::gradientInternalCoeffs() const
{
    return -1*valueFraction_*this->patch().deltaCoeffs();
}

Foam::tmp<Foam::scalarField>
Foam::thinConductiveWallFvPatchField::gradientBoundaryCoeffs() const
{
    // The matrix sees the EMF gradient only: the wall current enters it
    // through the conductances of manipulateMatrix()
    return lerp
    (
        emfGrad_,
        this->patch().deltaCoeffs()*refValue_,
        valueFraction_
    );
}


void Foam::thinConductiveWallFvPatchField::write(Ostream& os) const
{
    fvPatchField<scalar>::write(os);
    refValue_.writeEntry("refValue", os);
    refGrad_.writeEntry("refGradient", os);
    valueFraction_.writeEntry("valueFraction", os);
    cwall_.writeEntry("cwall", os);
    if (maxUncoupledFraction_ > 0)
    {
        os.writeEntry("maxUncoupledFraction", maxUncoupledFraction_);
    }
    fvPatchField<scalar>::writeValueEntry(os);
}


namespace Foam
{
    makePatchTypeField(fvPatchScalarField, thinConductiveWallFvPatchField);
} 


// ************************************************************************* //
