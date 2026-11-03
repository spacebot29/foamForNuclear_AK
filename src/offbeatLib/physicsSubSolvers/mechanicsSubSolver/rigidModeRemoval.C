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

#include "rigidModeRemoval.H"
#include "regionSplit.H"
#include "emptyPolyPatch.H"
#include "processorPolyPatch.H"
#include "symmetryPlanePolyPatch.H"
#include "symmetryPolyPatch.H"
#include "Pstream.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::rigidModeRemoval::rigidModeRemoval
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    type_(dict.lookupOrDefault<word>("type", "none")),
    springFactor_(dict.lookupOrDefault<scalar>("springFactor", 0.01)),
    twistFactor_(dict.lookupOrDefault<scalar>("twistFactor", springFactor_)),
    lateralFactor_(dict.lookupOrDefault<scalar>("lateralFactor", springFactor_)),
    axialFactor_(dict.lookupOrDefault<scalar>("axialFactor", springFactor_)),
    body_(),
    nBodies_(0),
    twist_(dict.lookupOrDefault<bool>("twist", true)),
    lateral_(dict.lookupOrDefault<bool>("lateral", false)),
    axial_(dict.lookupOrDefault<bool>("axial", false)),
    lateralAnchor_(dict.lookupOrDefault<word>("lateralAnchor", "zero")),
    report_(dict.lookupOrDefault<bool>("report", true)),
    axis_(dict.lookupOrDefault<vector>("axis", vector(0, 0, 1))),
    active_(),
    V_(),
    centre_(),
    Jaxis_(),
    nCells_(),
    twistBlocked_(),
    axialBlocked_(),
    nLateralBlocked_(),
    lateralDir_(),
    groupFactor_(),
    groupTwist_(),
    groupLateral_(),
    groupAxial_(),
    transLat_(),
    transAx_(),
    omega_(),
    springDiag_(),
    anchor_(),
    warned_(false)
{
    if (type_ != "perBody" && type_ != "spring")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown rigidModes type " << type_
            << ". Valid types are none, perBody and spring." << exit(FatalIOError);
    }

    if (lateralAnchor_ != "zero" && lateralAnchor_ != "oldTime")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown rigidModes lateralAnchor " << lateralAnchor_
            << ". Valid anchors are zero and oldTime." << exit(FatalIOError);
    }

    axis_ /= max(mag(axis_), SMALL);

    // Bodies: cell sets not connected through internal faces; the faces of the
    // regionCoupledOFFBEAT patches do not connect bodies
    boolList blocked(mesh_.nFaces(), false);

    forAll(mesh_.boundaryMesh(), patchi)
    {
        const polyPatch& pp = mesh_.boundaryMesh()[patchi];

        if (pp.type() == "regionCoupledOFFBEAT")
        {
            for (label facei = pp.start(); facei < pp.start() + pp.size(); facei++)
            {
                blocked[facei] = true;
            }
        }
    }

    const regionSplit rs(mesh_, blocked);
    body_ = labelList(rs);
    nBodies_ = returnReduce(max(max(body_), label(-1)), maxOp<label>()) + 1;

    // Bodies to process: all, or those owning one of the listed patches
    const wordList patchNames(dict.lookupOrDefault<wordList>("patches", wordList()));
    active_ = boolList(nBodies_, patchNames.empty());

    forAll(mesh_.boundaryMesh(), patchi)
    {
        const polyPatch& pp = mesh_.boundaryMesh()[patchi];

        forAll(patchNames, i)
        {
            if (patchNames[i] == pp.name())
            {
                forAll(pp.faceCells(), facei)
                {
                    active_[body_[pp.faceCells()[facei]]] = true;
                }
            }
        }
    }

    // Parallel: a body is active if it is active on any processor
    forAll(active_, bodyi)
    {
        label a = active_[bodyi];
        reduce(a, maxOp<label>());
        active_[bodyi] = a;
    }

    // Body geometry
    const scalarField& V = mesh_.V().field();
    const vectorField& C = mesh_.C().primitiveField();

    V_ = scalarField(nBodies_, 0.0);
    centre_ = vectorField(nBodies_, vector::zero);
    Jaxis_ = scalarField(nBodies_, 0.0);
    nCells_ = labelList(nBodies_, 0);

    forAll(V, celli)
    {
        const label bodyi = body_[celli];
        V_[bodyi] += V[celli];
        centre_[bodyi] += V[celli]*C[celli];
        nCells_[bodyi]++;
    }

    forAll(V_, bodyi)
    {
        reduce(V_[bodyi], sumOp<scalar>());
        reduce(centre_[bodyi], sumOp<vector>());
        reduce(nCells_[bodyi], sumOp<label>());
        centre_[bodyi] /= max(V_[bodyi], VSMALL);
    }

    forAll(V, celli)
    {
        const label bodyi = body_[celli];
        const vector r(C[celli] - centre_[bodyi]);
        Jaxis_[bodyi] += V[celli]*magSqr(r - axis_*(axis_ & r));
    }

    forAll(Jaxis_, bodyi)
    {
        reduce(Jaxis_[bodyi], sumOp<scalar>());
    }

    symmetryModes();

    // Groups of the selected modes with the same spring factor: one implicit
    // term per group (a single group when all factors are equal)
    const boolList modeOn({twist_, lateral_, axial_});
    const scalarList modeFactor({twistFactor_, lateralFactor_, axialFactor_});

    forAll(modeOn, modei)
    {
        if (!modeOn[modei])
        {
            continue;
        }

        label groupi = -1;

        forAll(groupFactor_, gi)
        {
            if (groupFactor_[gi] == modeFactor[modei])
            {
                groupi = gi;
            }
        }

        if (groupi < 0)
        {
            groupi = groupFactor_.size();
            groupFactor_.setSize(groupi + 1, modeFactor[modei]);
            groupTwist_.setSize(groupi + 1, false);
            groupLateral_.setSize(groupi + 1, false);
            groupAxial_.setSize(groupi + 1, false);
        }

        if (modei == 0)
        {
            groupTwist_[groupi] = true;
        }
        else if (modei == 1)
        {
            groupLateral_[groupi] = true;
        }
        else
        {
            groupAxial_[groupi] = true;
        }
    }

    Info<< "rigidModes " << type_ << ": " << nBodies_ << " bodies, axis " << axis_
        << ", twist " << twist_ << ", lateral " << lateral_
        << ", axial " << axial_;

    if (type_ == "spring")
    {
        Info<< ", twistFactor " << twistFactor_
            << ", lateralFactor " << lateralFactor_
            << ", axialFactor " << axialFactor_
            << ", lateralAnchor " << lateralAnchor_;
    }

    Info<< endl;

    transLat_ = vectorField(nBodies_, vector::zero);
    transAx_ = vectorField(nBodies_, vector::zero);
    omega_ = scalarField(nBodies_, 0.0);
    anchor_ = vectorField(nBodies_, vector::zero);

    forAll(V_, bodyi)
    {
        Info<< "    body " << bodyi << ": " << nCells_[bodyi] << " cells, volume "
            << V_[bodyi] << " m3, centre " << centre_[bodyi];

        if (!active_[bodyi])
        {
            Info<< ", not processed" << endl;
            continue;
        }

        // Modes treated for this body
        Info<< ", treated:";

        bool any(false);

        if (twist_ && !twistBlocked_[bodyi])
        {
            Info<< " twist";
            any = true;
        }

        if (lateral_ && nLateralBlocked_[bodyi] == 0)
        {
            Info<< " lateral";
            any = true;
        }
        else if (lateral_ && nLateralBlocked_[bodyi] == 1)
        {
            Info<< " lateral " << lateralDir_[bodyi];
            any = true;
        }

        if (axial_ && !axialBlocked_[bodyi])
        {
            Info<< " axial";
            any = true;
        }

        if (!any)
        {
            Info<< " none";
        }

        if (twistBlocked_[bodyi] || axialBlocked_[bodyi] || nLateralBlocked_[bodyi] > 0)
        {
            Info<< " (symmetry planes block:";

            if (twistBlocked_[bodyi])
            {
                Info<< " twist";
            }

            if (nLateralBlocked_[bodyi] > 0)
            {
                Info<< " " << nLateralBlocked_[bodyi] << " lateral direction(s)";
            }

            if (axialBlocked_[bodyi])
            {
                Info<< " axial";
            }

            Info<< ")";
        }

        Info<< endl;
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::rigidModeRemoval::~rigidModeRemoval()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::rigidModeRemoval::symmetryModes()
{
    // Area-weighted normals of the symmetry faces of each body: the lateral
    // part (plane containing the axis) and the axial part (plane normal to it)
    const scalar tol(1e-6);

    scalarField area(nBodies_, 0.0);
    symmTensorField sLat(nBodies_, symmTensor::zero);
    scalarField sAx(nBodies_, 0.0);

    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& p = mesh_.boundary()[patchi];

        if (!isA<symmetryPlanePolyPatch>(p.patch()) && !isA<symmetryPolyPatch>(p.patch()))
        {
            continue;
        }

        const vectorField& Sf = p.Sf();
        const scalarField& magSf = p.magSf();
        const labelUList& fc = p.faceCells();

        forAll(Sf, facei)
        {
            const vector n(Sf[facei]/max(magSf[facei], VSMALL));
            const scalar an(axis_ & n);

            if (mag(an) > tol && mag(an) < 1 - tol)
            {
                FatalErrorInFunction
                    << "Symmetry patch " << p.name() << " is neither parallel"
                    << " nor normal to the rigidModes axis " << axis_
                    << " (face normal " << n << ")." << exit(FatalError);
            }

            const label bodyi = body_[fc[facei]];
            const vector nLat(n - axis_*an);

            area[bodyi] += magSf[facei];
            sLat[bodyi] += magSf[facei]*sqr(nLat);
            sAx[bodyi] += magSf[facei]*sqr(an);
        }
    }

    forAll(area, bodyi)
    {
        reduce(area[bodyi], sumOp<scalar>());
        reduce(sLat[bodyi], sumOp<symmTensor>());
        reduce(sAx[bodyi], sumOp<scalar>());
    }

    // Orthonormal basis (e1, e2) of the plane normal to the axis
    const vector& a = axis_;
    const vector v
    (
        (mag(a.x()) <= mag(a.y()) && mag(a.x()) <= mag(a.z())) ? vector(1, 0, 0)
      : (mag(a.y()) <= mag(a.z()) ? vector(0, 1, 0) : vector(0, 0, 1))
    );
    vector e1(v - a*(a & v));
    e1 /= mag(e1);
    const vector e2(a ^ e1);

    twistBlocked_ = boolList(nBodies_, false);
    axialBlocked_ = boolList(nBodies_, false);
    nLateralBlocked_ = labelList(nBodies_, 0);
    lateralDir_ = vectorField(nBodies_, vector::zero);

    forAll(area, bodyi)
    {
        if (area[bodyi] < VSMALL)
        {
            continue;
        }

        axialBlocked_[bodyi] = sAx[bodyi]/area[bodyi] > tol;

        // Eigenvalues of the lateral normal tensor in the plane: the number
        // of non-zero ones is the number of blocked lateral directions
        const symmTensor S(sLat[bodyi]/area[bodyi]);
        const vector Se1(S & e1);
        const vector Se2(S & e2);
        const scalar s11(e1 & Se1);
        const scalar s12(e2 & Se1);
        const scalar s22(e2 & Se2);
        const scalar disc(sqrt(max(0.25*sqr(s11 - s22) + sqr(s12), 0.0)));
        const scalar lMax(0.5*(s11 + s22) + disc);
        const scalar lMin(0.5*(s11 + s22) - disc);

        if (lMin > tol)
        {
            nLateralBlocked_[bodyi] = 2;
        }
        else if (lMax > tol)
        {
            // S = lMax n n: the blocked normal n is along S e1 or S e2
            nLateralBlocked_[bodyi] = 1;
            const vector n(mag(Se1) >= mag(Se2) ? Se1 : Se2);
            lateralDir_[bodyi] = (a ^ n)/mag(a ^ n);
        }

        twistBlocked_[bodyi] = lMax > tol;
    }
}


void Foam::rigidModeRemoval::rigidPart
(
    const vectorField& d,
    vectorField& transLat,
    vectorField& transAx,
    scalarField& omega
) const
{
    const scalarField& V = mesh_.V().field();
    const vectorField& C = mesh_.C().primitiveField();

    // Mean displacement of each body
    vectorField dMean(nBodies_, vector::zero);

    forAll(d, celli)
    {
        dMean[body_[celli]] += V[celli]*d[celli];
    }

    transLat = vectorField(nBodies_, vector::zero);
    transAx = vectorField(nBodies_, vector::zero);

    forAll(dMean, bodyi)
    {
        reduce(dMean[bodyi], sumOp<vector>());
        dMean[bodyi] /= max(V_[bodyi], VSMALL);

        if (!active_[bodyi])
        {
            continue;
        }

        const vector axialPart(axis_*(axis_ & dMean[bodyi]));

        // Lateral: the whole plane, the direction left free by one symmetry
        // plane, or nothing
        if (lateral_ && nLateralBlocked_[bodyi] == 0)
        {
            transLat[bodyi] = dMean[bodyi] - axialPart;
        }
        else if (lateral_ && nLateralBlocked_[bodyi] == 1)
        {
            transLat[bodyi] = lateralDir_[bodyi]*(lateralDir_[bodyi] & dMean[bodyi]);
        }

        if (axial_ && !axialBlocked_[bodyi])
        {
            transAx[bodyi] = axialPart;
        }
    }

    // Twist about the axis through the body centroid
    omega = scalarField(nBodies_, 0.0);

    forAll(d, celli)
    {
        const label bodyi = body_[celli];
        omega[bodyi] += V[celli]*(axis_ & ((C[celli] - centre_[bodyi]) ^ d[celli]));
    }

    forAll(omega, bodyi)
    {
        reduce(omega[bodyi], sumOp<scalar>());
        omega[bodyi] =
            (twist_ && active_[bodyi] && !twistBlocked_[bodyi])
          ? omega[bodyi]/max(Jaxis_[bodyi], VSMALL)
          : 0.0;
    }
}


void Foam::rigidModeRemoval::report
(
    const volVectorField& D,
    const volSymmTensorField& sigma
)
{
    if (!report_)
    {
        return;
    }

    const word action(type_ == "perBody" ? "removed" : "held");

    // Net boundary force and torque (reaction carried by the treated modes)
    vectorField F(nBodies_, vector::zero);
    scalarField M(nBodies_, 0.0);
    scalarField fScale(nBodies_, 0.0);
    scalarField mScale(nBodies_, 0.0);

    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& p = mesh_.boundary()[patchi];

        if (isA<emptyPolyPatch>(p.patch()) || isA<processorPolyPatch>(p.patch()))
        {
            continue;
        }

        const vectorField t
        (
            (p.nf() & sigma.boundaryField()[patchi])*p.magSf()
        );
        const vectorField& Cf = p.Cf();
        const labelUList& fc = p.faceCells();

        forAll(t, facei)
        {
            const label bodyi = body_[fc[facei]];
            const vector r(Cf[facei] - centre_[bodyi]);
            const vector rp(r - axis_*(axis_ & r));

            F[bodyi] += t[facei];
            M[bodyi] += axis_ & (r ^ t[facei]);
            fScale[bodyi] += mag(t[facei]);
            mScale[bodyi] += mag(rp)*mag(t[facei]);
        }
    }

    // Spring force and torque on each body, -c (rigid part of D) summed over
    // the groups of modes, from the diagonal of the last solve and the rigid
    // part of the last apply
    vectorField Fs(nBodies_, vector::zero);
    scalarField Ms(nBodies_, 0.0);
    const bool spring(type_ == "spring" && springDiag_.size() == mesh_.nCells());

    if (spring)
    {
        const vectorField& C = mesh_.C().primitiveField();

        forAll(C, celli)
        {
            const label bodyi = body_[celli];

            if (!active_[bodyi])
            {
                continue;
            }

            const vector r(C[celli] - centre_[bodyi]);

            forAll(groupFactor_, gi)
            {
                const vector f
                (
                   -groupFactor_[gi]*springDiag_[celli]
                   *(
                        (groupLateral_[gi] ? transLat_[bodyi] - anchor_[bodyi] : vector::zero)
                      + (groupAxial_[gi] ? transAx_[bodyi] : vector::zero)
                      + (groupTwist_[gi] ? omega_[bodyi] : 0.0)*(axis_ ^ r)
                    )
                );

                Fs[bodyi] += f;
                Ms[bodyi] += axis_ & (r ^ f);
            }
        }
    }

    forAll(F, bodyi)
    {
        reduce(F[bodyi], sumOp<vector>());
        reduce(M[bodyi], sumOp<scalar>());
        reduce(fScale[bodyi], sumOp<scalar>());
        reduce(mScale[bodyi], sumOp<scalar>());
        reduce(Fs[bodyi], sumOp<vector>());
        reduce(Ms[bodyi], sumOp<scalar>());
    }

    // Warning limit of the spring force and torque relative to the sum of
    // the absolute boundary forces and moments of the body
    const scalar warnRatio(1e-3);

    forAll(F, bodyi)
    {
        Info<< "rigidModes: body " << bodyi << " " << action
            << ": translation " << transLat_[bodyi] + transAx_[bodyi]
            << " m, twist " << omega_[bodyi] << " rad;"
            << " net boundary force " << F[bodyi] << " N ("
            << mag(F[bodyi])/max(fScale[bodyi], VSMALL) << " of sum|f|), torque about axis "
            << M[bodyi] << " N.m ("
            << mag(M[bodyi])/max(mScale[bodyi], VSMALL) << " of sum|r f|)" << endl;

        if (spring && active_[bodyi])
        {
            const scalar fRatio(mag(Fs[bodyi])/max(fScale[bodyi], VSMALL));
            const scalar mRatio(mag(Ms[bodyi])/max(mScale[bodyi], VSMALL));

            Info<< "rigidModes: body " << bodyi << " spring force " << Fs[bodyi]
                << " N (" << fRatio << " of sum|f|), spring torque " << Ms[bodyi]
                << " N.m (" << mRatio << " of sum|r f|)" << endl;

            if (!warned_ && max(fRatio, mRatio) > warnRatio)
            {
                WarningInFunction
                    << "rigidModes spring on body " << bodyi << " carries "
                    << fRatio << " of the boundary force and " << mRatio
                    << " of the boundary moment (limit " << warnRatio
                    << "): it holds a real load. Reduce the spring factor or"
                    << " switch off the mode for this body (printed once)."
                    << endl;

                warned_ = true;
            }
        }
    }
}


void Foam::rigidModeRemoval::apply(volVectorField& D)
{
    // Spring: the rigid part is only recorded for the report (read-only
    // access, primitiveFieldRef would mark D as changed)
    rigidPart(D.primitiveField(), transLat_, transAx_, omega_);

    if (type_ == "perBody" && (twist_ || lateral_ || axial_))
    {
        const vectorField& C = mesh_.C().primitiveField();
        vectorField& d = D.primitiveFieldRef();

        forAll(d, celli)
        {
            const label bodyi = body_[celli];
            d[celli] -=
                transLat_[bodyi] + transAx_[bodyi]
              + omega_[bodyi]*(axis_ ^ (C[celli] - centre_[bodyi]));
        }

        D.correctBoundaryConditions();
    }
}


void Foam::rigidModeRemoval::constrain(fvVectorMatrix& DEqn)
{
    if (type_ != "spring")
    {
        return;
    }

    const vectorField& C = mesh_.C().primitiveField();
    const vectorField& d = DEqn.psi().primitiveField();

    vectorField transLat;
    vectorField transAx;
    scalarField omega;
    rigidPart(d, transLat, transAx, omega);

    // Lateral anchor: rigid lateral translation at the start of the time step
    // (D only: for an increment DD the zero anchor already is the start)
    if (lateral_ && lateralAnchor_ == "oldTime")
    {
        if (DEqn.psi().name() != "D")
        {
            FatalErrorInFunction
                << "rigidModes lateralAnchor oldTime needs the total"
                << " displacement D, not " << DEqn.psi().name()
                << ". Use lateralAnchor zero." << exit(FatalError);
        }

        vectorField transAx0;
        scalarField omega0;
        rigidPart(DEqn.psi().oldTime().primitiveField(), anchor_, transAx0, omega0);
    }

    // Spring c_g (D - (D* - rigid part of D*) - anchor) for each group g of
    // modes, D* the current iterate: at convergence only -c_g (rigid part of
    // D - anchor) is left, a force on the free modes that does not act on the
    // deformation
    springDiag_ = DEqn.diag();

    forAll(groupFactor_, gi)
    {
        const scalarField c(groupFactor_[gi]*springDiag_);

        // Bodies on which the symmetry planes leave a mode of this group free
        // (no term at all, not even c (D - D*), where every mode is blocked)
        boolList groupOn(nBodies_, false);

        forAll(groupOn, bodyi)
        {
            groupOn[bodyi] =
                active_[bodyi]
             && (
                    (groupTwist_[gi] && !twistBlocked_[bodyi])
                 || (groupLateral_[gi] && nLateralBlocked_[bodyi] < 2)
                 || (groupAxial_[gi] && !axialBlocked_[bodyi])
                );
        }

        forAll(d, celli)
        {
            const label bodyi = body_[celli];

            if (!groupOn[bodyi])
            {
                continue;
            }

            vector trans(vector::zero);
            vector anchor(vector::zero);

            if (groupLateral_[gi])
            {
                trans += transLat[bodyi];
                anchor = anchor_[bodyi];
            }

            if (groupAxial_[gi])
            {
                trans += transAx[bodyi];
            }

            const scalar omg(groupTwist_[gi] ? omega[bodyi] : 0.0);

            const vector rigid
            (
                trans - anchor
              + omg*(axis_ ^ (C[celli] - centre_[bodyi]))
            );

            DEqn.diag()[celli] += c[celli];
            DEqn.source()[celli] += c[celli]*(d[celli] - rigid);
        }
    }
}


Foam::autoPtr<Foam::rigidModeRemoval> Foam::rigidModeRemoval::New
(
    const fvMesh& mesh,
    const dictionary& stressControl
)
{
    if (!stressControl.found("rigidModes"))
    {
        return autoPtr<rigidModeRemoval>();
    }

    const dictionary& dict = stressControl.subDict("rigidModes");

    if (dict.lookupOrDefault<word>("type", "none") == "none")
    {
        return autoPtr<rigidModeRemoval>();
    }

    return autoPtr<rigidModeRemoval>(new rigidModeRemoval(mesh, dict));
}


// ************************************************************************* //
