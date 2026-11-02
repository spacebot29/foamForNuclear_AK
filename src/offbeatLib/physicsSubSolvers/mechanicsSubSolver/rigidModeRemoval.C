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
    trans_(),
    omega_(),
    springCoeff_(),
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

    Info<< "rigidModes " << type_ << ": " << nBodies_ << " bodies, axis " << axis_
        << ", twist " << twist_ << ", lateral " << lateral_
        << ", axial " << axial_;

    if (type_ == "spring")
    {
        Info<< ", springFactor " << springFactor_
            << ", lateralAnchor " << lateralAnchor_;
    }

    Info<< endl;

    trans_ = vectorField(nBodies_, vector::zero);
    omega_ = scalarField(nBodies_, 0.0);
    anchor_ = vectorField(nBodies_, vector::zero);

    forAll(V_, bodyi)
    {
        Info<< "    body " << bodyi << ": " << nCells_[bodyi] << " cells, volume "
            << V_[bodyi] << " m3, centre " << centre_[bodyi]
            << (active_[bodyi] ? "" : ", not processed") << endl;
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::rigidModeRemoval::~rigidModeRemoval()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::rigidModeRemoval::rigidPart
(
    const vectorField& d,
    vectorField& trans,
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

    trans = vectorField(nBodies_, vector::zero);

    forAll(dMean, bodyi)
    {
        reduce(dMean[bodyi], sumOp<vector>());
        dMean[bodyi] /= max(V_[bodyi], VSMALL);

        if (!active_[bodyi])
        {
            continue;
        }

        const vector axialPart(axis_*(axis_ & dMean[bodyi]));

        if (lateral_)
        {
            trans[bodyi] += dMean[bodyi] - axialPart;
        }

        if (axial_)
        {
            trans[bodyi] += axialPart;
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
        omega[bodyi] = (twist_ && active_[bodyi]) ? omega[bodyi]/max(Jaxis_[bodyi], VSMALL) : 0.0;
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

    // Spring force and torque on each body, -c (rigid part of D), from the
    // coefficients of the last solve and the rigid part of the last apply
    vectorField Fs(nBodies_, vector::zero);
    scalarField Ms(nBodies_, 0.0);
    const bool spring(type_ == "spring" && springCoeff_.size() == mesh_.nCells());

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
            const vector f
            (
               -springCoeff_[celli]
               *(trans_[bodyi] - anchor_[bodyi] + omega_[bodyi]*(axis_ ^ r))
            );

            Fs[bodyi] += f;
            Ms[bodyi] += axis_ & (r ^ f);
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
            << ": translation " << trans_[bodyi]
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
                    << "): it holds a real load. Reduce springFactor or switch"
                    << " off lateral for this body (printed once)." << endl;

                warned_ = true;
            }
        }
    }
}


void Foam::rigidModeRemoval::apply(volVectorField& D)
{
    const vectorField& C = mesh_.C().primitiveField();
    vectorField& d = D.primitiveFieldRef();

    rigidPart(d, trans_, omega_);

    // Spring: the rigid part is only recorded for the report
    if (type_ == "perBody" && (twist_ || lateral_ || axial_))
    {
        forAll(d, celli)
        {
            const label bodyi = body_[celli];
            d[celli] -= trans_[bodyi] + omega_[bodyi]*(axis_ ^ (C[celli] - centre_[bodyi]));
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

    vectorField trans;
    scalarField omega;
    rigidPart(d, trans, omega);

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

        scalarField omega0;
        rigidPart(DEqn.psi().oldTime().primitiveField(), anchor_, omega0);

        forAll(anchor_, bodyi)
        {
            anchor_[bodyi] -= axis_*(axis_ & anchor_[bodyi]);
        }
    }

    // Spring c (D - (D* - rigid part of D*) - anchor), D* the current
    // iterate: at convergence only -c (rigid part of D - anchor) is left, a
    // force on the free modes that does not act on the deformation
    springCoeff_ = springFactor_*DEqn.diag();
    const scalarField& c = springCoeff_;

    forAll(d, celli)
    {
        const label bodyi = body_[celli];

        if (!active_[bodyi])
        {
            continue;
        }

        const vector rigid
        (
            trans[bodyi] - anchor_[bodyi]
          + omega[bodyi]*(axis_ ^ (C[celli] - centre_[bodyi]))
        );

        DEqn.diag()[celli] += c[celli];
        DEqn.source()[celli] += c[celli]*(d[celli] - rigid);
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
