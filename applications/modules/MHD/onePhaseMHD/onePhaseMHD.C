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

#include "onePhaseMHD.H"
#include "addToRunTimeSelectionTable.H"
#include "pimpleControl.H"
#include "thinConductiveWallFvPatchField.H"
#include "integralHartmannFvPatchField.H"
#include "electricallyCoupledMixedFvPatchScalarField.H"
#include "snGradScheme.H"
#include "surfaceInterpolationScheme.H"
#include "linear.H"
#include "unitConversion.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(onePhaseMHD, 0);
    addToRunTimeSelectionTable
    (
        solver,
        onePhaseMHD,
        dynamicFvMesh
    );
}
}

// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::dictionary Foam::solvers::onePhaseMHD::MHDControls() const
{
    return mesh_.solutionDict().subOrEmptyDict("onePhaseMHD");
}


void Foam::solvers::onePhaseMHD::checkThinWallCorners() const
{
    // The thin-wall conditions take the tangential Laplacian of Pot from the
    // cell Laplacian, which also contains the current through the other
    // boundary faces of the cell. Where two current-carrying thin-wall faces
    // share a cell, the two wall currents are not connected: verification
    // runs diverged or converged to flow rates 55-62 % too low. A thin wall
    // that shares its cell with a fixed-value or coupled Pot face has not
    // been verified.
    // Not detected: convex corners, where the two wall faces belong to
    // different cells, and thin-wall patches that end next to a fluid cell.

    const fvBoundaryMesh& patches = mesh_.boundary();
    const label nPatches = mesh_.boundaryMesh().nNonProcessor();

    // Pot condition of a boundary face: 1 current-carrying thin wall
    // (integralHartmann, thinConductiveWall with cwall > 0), 2 other
    // current-carrying condition (fixed value, coupled wall), 0 otherwise
    auto faceKind = [&](const label patchi, const label facei) -> label
    {
        const fvPatchScalarField& pf = Pot_.boundaryField()[patchi];

        if (isA<integralHartmannFvPatchField>(pf))
        {
            // The Hartmann layer conducts also with cwall 0
            return 1;
        }
        if (isA<thinConductiveWallFvPatchField>(pf))
        {
            // cwall 0 is an insulating wall
            return
            (
                refCast<const thinConductiveWallFvPatchField>(pf)
                    .cwall()[facei] > 0
              ? 1
              : 0
            );
        }
        return pf.fixesValue() ? 2 : 0;
    };

    // Per cell: current-carrying thin-wall faces and other current-carrying
    // faces
    labelList nThinWall(mesh_.nCells(), Zero);
    labelList nOther(mesh_.nCells(), Zero);

    for (label patchi = 0; patchi < nPatches; ++patchi)
    {
        if (patches[patchi].coupled())
        {
            continue;
        }

        const labelUList& faceCells = patches[patchi].faceCells();

        forAll(faceCells, facei)
        {
            const label kind = faceKind(patchi, facei);

            if (kind == 1)
            {
                ++nThinWall[faceCells[facei]];
            }
            else if (kind == 2)
            {
                ++nOther[faceCells[facei]];
            }
        }
    }

    // Corner cells (two or more thin-wall faces) and cells where a thin wall
    // meets another current-carrying face, with the patches involved
    label nCorner = 0;
    label nMixed = 0;
    forAll(nThinWall, celli)
    {
        if (nThinWall[celli] > 1)
        {
            ++nCorner;
        }
        else if (nThinWall[celli] == 1 && nOther[celli])
        {
            ++nMixed;
        }
    }

    boolList cornerPatch(nPatches, false);
    boolList mixedPatch(nPatches, false);

    for (label patchi = 0; patchi < nPatches; ++patchi)
    {
        if (patches[patchi].coupled())
        {
            continue;
        }

        const labelUList& faceCells = patches[patchi].faceCells();

        forAll(faceCells, facei)
        {
            const label celli = faceCells[facei];

            if (!faceKind(patchi, facei))
            {
                continue;
            }
            if (nThinWall[celli] > 1)
            {
                cornerPatch[patchi] = true;
            }
            else if (nThinWall[celli] == 1 && nOther[celli])
            {
                mixedPatch[patchi] = true;
            }
        }
    }

    reduce(nCorner, sumOp<label>());
    reduce(nMixed, sumOp<label>());

    DynamicList<word> cornerPatches;
    DynamicList<word> mixedPatches;

    for (label patchi = 0; patchi < nPatches; ++patchi)
    {
        if (returnReduceOr(cornerPatch[patchi]))
        {
            cornerPatches.append(patches[patchi].name());
        }
        if (returnReduceOr(mixedPatch[patchi]))
        {
            mixedPatches.append(patches[patchi].name());
        }
    }

    if (nCorner)
    {
        if
        (
            !MHDControls().getOrDefault<bool>("allowThinWallCorners", false)
        )
        {
            FatalErrorInFunction
                << nCorner << " cells have current-carrying thin-wall Pot"
                << " conditions (integralHartmann, or thinConductiveWall with"
                << " cwall > 0) on two or more faces, at corners of the"
                << " patches " << flatOutput(cornerPatches) << "." << nl
                << "    The two wall currents are not connected at such"
                << " corners: in verification runs the solution diverged or"
                << " converged to flow rates 55-62 % too low." << nl
                << "    Model the walls that meet at the corner as solid"
                << " regions (electricallyCoupledMixed), or make one of them"
                << " insulating over its whole length (zeroGradient, or"
                << " thinConductiveWall with cwall 0). Moving only the corner"
                << " faces to an insulating patch does not help: the wall"
                << " current then leaks where the thin-wall patch ends." << nl
                << "    To run anyway, set allowThinWallCorners true; in the"
                << " onePhaseMHD dictionary of fvSolution."
                << exit(FatalError);
        }

        WarningInFunction
            << nCorner << " cells have current-carrying thin-wall Pot"
            << " conditions on two or more faces (patches "
            << flatOutput(cornerPatches) << "; allowThinWallCorners true):"
            << " the wall currents are not connected in these cells." << endl;
    }

    if (nMixed)
    {
        WarningInFunction
            << nMixed << " cells have a current-carrying thin-wall Pot"
            << " condition and a fixed-value or electrically coupled Pot face"
            << " (patches " << flatOutput(mixedPatches) << "). Such corners"
            << " have not been verified: check the results against a set-up"
            << " without them." << endl;
    }
}


void Foam::solvers::onePhaseMHD::checkEmptyDirections()
{
    if (checkEmptyU_)
    {
        // OpenFOAM does not solve the velocity along an empty direction
        const scalar Umax = gMax(mag(U_.primitiveField()));
        const scalar Ulost =
            gMax(mag(cmptMultiply(U_.primitiveField(), emptyDirections_)));

        if (Umax > VSMALL && Ulost > 0.01*Umax)
        {
            WarningInFunction
                << "Region " << mesh_.name() << " has a 2-D mesh (empty"
                << " direction " << emptyDirections_ << "), and U has a part"
                << " along the empty direction, up to " << 100*Ulost/Umax
                << " % of its largest value. OpenFOAM does not solve the"
                << " velocity along an empty direction, so a flow normal to"
                << " the plane is not computed: for a duct cross-section, use"
                << " one cyclic cell along the flow, as the MHD tutorials do"
                << " (MHD user guide, limitations)" << endl;

            checkEmptyU_ = false;
        }
    }

    if (checkEmptyUxB_)
    {
        // The current flows through the faces: the part of U x B0 along an
        // empty direction, which has no faces, drives none
        const vectorField UxB(U_.primitiveField() ^ B0_.primitiveField());
        const scalar UxBmax = gMax(mag(UxB));
        const scalar UxBlost = gMax(mag(cmptMultiply(UxB, emptyDirections_)));

        if (UxBmax > VSMALL && UxBlost > 0.01*UxBmax)
        {
            WarningInFunction
                << "Region " << mesh_.name() << " has a 2-D mesh (empty"
                << " direction " << emptyDirections_ << "), and U x B0 has a"
                << " part along the empty direction, up to "
                << 100*UxBlost/UxBmax << " % of its largest value. No current"
                << " flows along an empty direction: that part drives no"
                << " current and gives no Lorentz force, e.g. a flow in the"
                << " plane across B0 is not braked; on a 2-D mesh only the part"
                << " of B0 normal to the plane acts on the flow. Otherwise use"
                << " a 3-D mesh; a cyclic third direction carries the current"
                << " but short-circuits its net value (MHD user guide,"
                << " limitations)" << endl;

            checkEmptyUxB_ = false;
        }
    }
}


Foam::solvers::onePhaseMHD::potNonOrthCorrection
Foam::solvers::onePhaseMHD::potNonOrthScheme
(
    const word& laplacianName,
    scalar& limitCoeff
) const
{
    // "Gauss <interpolation> <snGrad>", read as fv::laplacianScheme and
    // limitedSnGrad read it
    limitCoeff = 1;

    ITstream& is = mesh_.laplacianScheme(laplacianName);

    if (word(is) != "Gauss")
    {
        return potNonOrthCorrection::scheme;
    }

    // A bare "Gauss" means "Gauss linear corrected"
    if (is.eof())
    {
        return potNonOrthCorrection::current;
    }

    surfaceInterpolationScheme<scalar>::New(mesh_, is);

    const label snGradStart = is.tokenIndex();
    tmp<fv::snGradScheme<scalar>> tsnGrad
    (
        fv::snGradScheme<scalar>::New(mesh_, is)
    );

    if (tsnGrad().type() == "corrected")
    {
        return potNonOrthCorrection::current;
    }
    else if (!tsnGrad().corrected())
    {
        return potNonOrthCorrection::none;
    }
    else if (tsnGrad().type() == "limited")
    {
        // "limited <psi>" or "limited <scheme> <psi>"
        is.seek(snGradStart);
        const word limitedType(is);
        token next(is);

        if (next.isNumber())
        {
            limitCoeff = next.number();
        }
        else
        {
            is.putBack(next);
            const word correctedType
            (
                fv::snGradScheme<scalar>::New(mesh_, is)().type()
            );

            if (correctedType != "corrected")
            {
                return potNonOrthCorrection::scheme;
            }

            limitCoeff = readScalar(is);
        }

        return
        (
            limitCoeff > 0
          ? potNonOrthCorrection::current
          : potNonOrthCorrection::none
        );
    }

    return potNonOrthCorrection::scheme;
}


void Foam::solvers::onePhaseMHD::currentNonOrthCorrection
(
    fvScalarMatrix& PotLaplacian,
    const surfaceScalarField& sigmaf,
    const scalar limitCoeff
) const
{
    // A corrected Laplacian adds sigma_f |S_f| k_f.(grad Pot)_f to the
    // two-point flux, with the Gauss gradient of Pot. Here grad Pot is taken
    // from Ohm's law instead, U x B - J/sigma, with the cell current J
    // reconstructed from the face currents (JnonOrth_), so that
    //     J_f |S_f| = sigma_f (U x B)_f.(S_f - |S_f| k_f)
    //               - sigma_f |S_f| dc_f (Pot_N - Pot_P) + |S_f| k_f.J_f
    // Both are consistent (the new form is exact for a uniform current where
    // the boundary fluxes are). In the core of the flow, however, the current
    // is a small difference of large terms, U x B and grad Pot. With the Gauss
    // gradient the error of the correction can exceed the current itself, and
    // through the Lorentz force it feeds energy into grid-scale velocity
    // modes: on non-orthogonal meshes the solver is then unstable, at a rate
    // that grows with Ha^2 and with the non-orthogonality. The correction
    // built from the current is as small as the current. On orthogonal meshes
    // k_f = 0 and the results change only by round-off.
    surfaceScalarField corrFlux
    (
        mesh_.magSf()
       *(
            mesh_.nonOrthCorrectionVectors()
          & (sigmaf*UxBf_ - linearInterpolate(JnonOrth_))
        )
    );

    if (limitCoeff < 1)
    {
        // As limitedSnGrad: |correction| <= psi/(1 - psi) |two-point part|.
        // limitedSnGrad also applies this with psi = 1, which zeroes the
        // correction where the two-point gradient is exactly zero; here
        // psi = 1 means the full correction, as with corrected
        corrFlux *= min
        (
            limitCoeff
           *mag
            (
                sigmaf*mesh_.magSf()
               *fv::snGradScheme<scalar>::snGrad
                (
                    Pot_,
                    mesh_.nonOrthDeltaCoeffs(),
                    "SndGrad"
                )
            )
           /(
                (1 - limitCoeff)*mag(corrFlux)
              + dimensionedScalar(corrFlux.dimensions(), SMALL)
            ),
            dimensionedScalar("one", dimless, 1.0)
        );
    }

    // The scalar-gamma Gauss Laplacian has a zero source apart from the
    // divergence of its correction (the boundary terms enter at the solve),
    // so the source is set, not adjusted: the scheme's correction is replaced
    // exactly, in the source and in the flux added by flux()
    PotLaplacian.source() = -mesh_.V()*fvc::div(corrFlux)().primitiveField();
    *PotLaplacian.faceFluxCorrectionPtr() = corrFlux;
}


void Foam::solvers::onePhaseMHD::updateJnonOrth
(
    const surfaceScalarField& Jflux
)
{
    // Under-relaxed from sweep to sweep and across outer iterations and time
    // steps (fvSolution: onePhaseMHD { nonOrthCurrentRelaxation; }).
    // Unrelaxed, the deferred correction overshoots: its iteration
    // eigenvalues reach -0.55 on a 29 deg mesh, -0.97 on a 39 deg one and
    // about -1.3 tan^2 of the largest non-orthogonality beyond. The default,
    // min(0.5, cos^2) of the largest non-orthogonality, keeps the iteration
    // contracting; 0.7 diverged on the 39 deg mesh with
    // nNonOrthogonalCorrectors 0, through the coupling with the momentum
    // equation
    const dictionary MHDDict(MHDControls());

    const scalar JnonOrthRelax
    (
        MHDDict.getOrDefault<scalar>
        (
            "nonOrthCurrentRelaxation",
            JnonOrthRelaxDefault_
        )
    );

    if (JnonOrthRelax <= 0 || JnonOrthRelax > 1)
    {
        FatalIOErrorInFunction(MHDDict)
            << "nonOrthCurrentRelaxation must be in (0, 1], not "
            << JnonOrthRelax << exit(FatalIOError);
    }

    // Cell current from the face currents (exact for a uniform current on
    // any cell shape), under-relaxed
    JnonOrth_ =
        JnonOrthRelax
       *(
            fvc::surfaceIntegrate(Jflux*mesh_.Cf())
          - mesh_.C()*fvc::surfaceIntegrate(Jflux)
        )
      + (1 - JnonOrthRelax)*JnonOrth_;
    JnonOrth_.correctBoundaryConditions();
}


Foam::scalar Foam::solvers::onePhaseMHD::potCouplingResidual() const
{
    // The patch types are the same on all processors, and the coupling
    // residuals are global
    scalar res = potResidual_;

    for (const fvPatchScalarField& pf : Pot_.boundaryField())
    {
        const auto* ecmPtr =
            isA<compressible::electricallyCoupledMixedFvPatchScalarField>(pf);

        if (ecmPtr && ecmPtr->relaxed())
        {
            res = Foam::max(res, ecmPtr->couplingResidual());
        }
    }

    return res;
}


void Foam::solvers::onePhaseMHD::restartPotRelaxation()
{
    typedef compressible::electricallyCoupledMixedFvPatchScalarField
        coupledType;

    // No update of the event number of Pot: only the state of the
    // conditions changes
    for (fvPatchScalarField& pf : Pot_.boundaryFieldRef(false))
    {
        auto* ecmPtr = dynamic_cast<coupledType*>(&pf);

        if (ecmPtr)
        {
            ecmPtr->restartRelaxation();
        }
    }
}


Foam::labelList Foam::solvers::onePhaseMHD::potRelaxationUpdates() const
{
    labelList nUpdates(Pot_.boundaryField().size(), -1);

    forAll(Pot_.boundaryField(), patchi)
    {
        const auto* ecmPtr =
            isA<compressible::electricallyCoupledMixedFvPatchScalarField>
            (
                Pot_.boundaryField()[patchi]
            );

        if (ecmPtr && ecmPtr->relaxed())
        {
            nUpdates[patchi] = ecmPtr->nUpdates();
        }
    }

    return nUpdates;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::onePhaseMHD::onePhaseMHD
(
    dynamicFvMesh& mesh_
)
:
    solver(mesh_),
    mesh_(mesh_),
    pimple_(mesh_),

    pThermo_(fluidThermo::New(mesh_)),
    thermo_(pThermo_()),

    rho_
    (
        IOobject
        (
            "rho",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        thermo_.rho()
    ),

    p_(thermo_.p()),

    p_rgh_
    (
        IOobject
        (
            "p_rgh",
            mesh_.time().timeName(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_
    ),

    U_
    (
        IOobject
        (
            "U",
            mesh_.time().timeName(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_
    ),

    phi_
    (
        IOobject
        (
            "phi",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        linearInterpolate(rho_*U_) & mesh_.Sf()
    ),

    pressureControl_(p_, rho_, pimple_.dict(), false),

    turbulence_
    (
        compressible::turbulenceModel::New
        (
            rho_,
            U_,
            phi_,
            thermo_
        )
    ),

    initialMass_(fvc::domainIntegrate(rho_)),

    g_
    (
        IOobject
        (
            "g",
            mesh_.time().constant(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    hRef_
    (
        IOobject
        (
            "hRef",
            mesh_.time().constant(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        dimensionedScalar("hRef", dimLength, 0)
    ),
    gh_
    (
        "gh",
        (g_ & mesh_.C()) + mag(g_)*hRef_
    ),
    ghf_
    (
        "ghf_",
        (g_ & mesh_.Cf()) + mag(g_)*hRef_
    ),

    pRefCell_
    (
        pimple_.dict().getOrDefault<label>("pRefCell", 0)
    ),
    pRefValue_
    (
        pimple_.dict().getOrDefault<scalar>("pRefValue", 0)
    ),

    dpdt_
    (
        IOobject
        (
            "dpdt",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        fvc::ddt(p_)
    ),

    K_
    (
        "K",
        0.5*magSqr(U_)
    ),

    fvOptions_(fv::options::New(mesh_)),
    T_(thermo_.T()),
    rhoMax_("rhoMax", dimDensity, GREAT, pimple_.dict()),
    rhoMin_("rhoMin", dimDensity, Zero, pimple_.dict()),
    MRF_(mesh_),

    Pot_
    (
        IOobject
        (
            "Pot",
            mesh_.time().timeName(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_
    ),

    PotRefCell_
    (
        MHDControls().getOrDefault<label>("PotRefCell", 0)
    ),
    PotRefValue_
    (
        MHDControls().getOrDefault<scalar>("PotRefValue", 0)
    ),

    Jn_
    (
        IOobject
        (
            "Jn",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh_,
        dimensionedScalar("Jn", dimensionSet(0, -2, 0, 0, 0, 1, 0), 0.0)
    ),

    Jc_
    (
        IOobject
        (
            "Jc",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        fvc::reconstruct(Jn_ * mesh_.magSf())
    ),

    JnonOrth_
    (
        IOobject
        (
            "JnonOrth",
            mesh_.time().timeName(),
            mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedVector(Jn_.dimensions(), Zero)
    ),

    JnonOrthRelaxDefault_(0.5),

    divJ_
    (
        IOobject
        (
            "divJ",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        fvc::div(Jn_ * mesh_.magSf())
    ),

    lorentz_
    (
        IOobject
        (
            "lorentz",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedVector
        (
            "lorentz",
            dimensionSet(1, -2, -2, 0, 0, 0, 0),
            vector::zero
        )
    ),

    B0_
    (
        IOobject
        (
            "B0",
            mesh_.time().timeName(),
            mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_
    ),

    gradPot_
    (
        IOobject
        (
            "gradPot",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        fvc::grad(Pot_)
    ),

    UxBf_
    (
        IOobject
        (
            "UxBf",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            true
        ),
        // References as operands of ^ (see UEqn.H)
        fvc::interpolate(U_).cref() ^ fvc::interpolate(B0_).cref()
    ),

    surfLap_
    (
        IOobject
        (
            "surfLap",
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            true
        ),
        fvc::interpolate(fvc::laplacian(Pot_))
    ),

    pSigmaModel_(new Foam::sigmaModel(mesh_)),
    sigma_(pSigmaModel_->sigma()),
    residual_(0),
    energyResidual_(0),
    potResidual_(0),
    tightPotentialCoupling_
    (
        MHDControls().getOrDefault<bool>("tightPotentialCoupling", false)
    ),
    cumulativeContErr_(0),
    warnedNoNbrSolve_(false),
    emptyDirections_
    (
        mesh_.solutionD().x() < 0 ? 1 : 0,
        mesh_.solutionD().y() < 0 ? 1 : 0,
        mesh_.solutionD().z() < 0 ? 1 : 0
    ),
    checkEmptyU_(mag(emptyDirections_) > 0),
    checkEmptyUxB_(false)
{
    // Any Pot patch that relaxes its neighbour potential (-1 for the others)
    bool relaxedPot = false;
    for (const label nUpdates : potRelaxationUpdates())
    {
        relaxedPot = relaxedPot || nUpdates >= 0;
    }

    if (tightPotentialCoupling_)
    {
        Info<< "onePhaseMHD: the potential is also solved in the tightly"
            << " coupled sweeps of the region loop" << endl;
    }
    else if (relaxedPot)
    {
        WarningInFunction
            << "Pot patches of region " << mesh_.name() << " relax their"
            << " neighbour potential, which has no effect without"
            << " tightPotentialCoupling in the onePhaseMHD dictionary of "
            << mesh_.solution().objectRelPath() << endl;
    }

    if (!pimple_.dict().found("solveEnergy"))
    {
        Info<< "onePhaseMHD: no solveEnergy in PIMPLE: the energy equation"
            << " is not solved" << endl;
    }

    // Optional time-step limit (maxDeltaT()). GeN-Foam asks the solvers for
    // their limit only with adjustTimeStep
    if (mesh_.time().controlDict().found("maxMagneticDampingNumber"))
    {
        const scalar maxDampingNumber =
            mesh_.time().controlDict().get<scalar>("maxMagneticDampingNumber");

        if (maxDampingNumber <= 0)
        {
            FatalIOErrorInFunction(mesh_.time().controlDict())
                << "maxMagneticDampingNumber must be positive, not "
                << maxDampingNumber << exit(FatalIOError);
        }

        if
        (
            !mesh_.time().controlDict().getOrDefault<bool>
            (
                "adjustTimeStep",
                false
            )
        )
        {
            WarningInFunction
                << "maxMagneticDampingNumber has no effect without"
                << " adjustTimeStep yes" << endl;
        }
    }

    // As in the other PIMPLE solvers: e.g. a RAS model computes nut from the
    // initial k and omega here (nothing to do for a laminar model)
    turbulence_->validate();

    // p_rgh fluxes are needed by pEqn.H whether or not p_rgh needs a reference
    mesh_.setFluxRequired(p_rgh_.name());

    // The face current is taken from the Pot fluxes (PotEqn.H)
    mesh_.setFluxRequired(Pot_.name());

    if
    (
        mesh_.relaxEquation(Pot_.name())
     || mesh_.relaxEquation(Pot_.name() + "Final")
    )
    {
        WarningInFunction
            << "Equation relaxation factors for Pot are ignored: the"
            << " potential equation is solved without under-relaxation"
            << endl;
    }

    if (p_rgh_.needReference())
    {
        setRefCell
        (
            p_,
            p_rgh_,
            pimple_.dict(),
            pRefCell_,
            pRefValue_
        );
    }
    if (Pot_.needReference())
    {
        // No Pot condition fixes a value (fixedValue, or a mixed condition
        // such as electricallyCoupledMixed): Pot is defined up to a constant
        const dictionary MHDDict(MHDControls());

        if
        (
            !(MHDDict.found("PotRefCell") || MHDDict.found("PotRefPoint"))
         || !MHDDict.found("PotRefValue")
        )
        {
            FatalIOErrorInFunction(MHDDict)
                << "The potential Pot of region " << mesh_.name()
                << " needs a reference level: none of its boundary"
                << " conditions fixes a value (fixedValue, or"
                << " electricallyCoupledMixed at a wall coupled to another"
                << " region), so Pot is defined only up to a constant. This"
                << " is the case when all the walls are insulating"
                << " (zeroGradient) or thin walls (thinConductiveWall,"
                << " integralHartmann)." << nl
                << "    Give PotRefCell (a cell label) or PotRefPoint (a point),"
                << " and PotRefValue [V], in the onePhaseMHD dictionary of "
                << mesh_.solution().objectRelPath() << ", e.g." << nl
                << "    onePhaseMHD { PotRefCell 0; PotRefValue 0; }"
                << exit(FatalIOError);
        }

        setRefCell(Pot_, MHDDict, PotRefCell_, PotRefValue_);
    }

    checkThinWallCorners();

    pSigmaModel_->correct(T_);
    sigma_ = pSigmaModel_->sigma();

    // Non-orthogonal correction of the face current (PotEqn.H)
    {
        scalar limitCoeff = 1;
        const potNonOrthCorrection potCorr = potNonOrthScheme
        (
            "laplacian(interpolate(" + sigma_.name() + ")," + Pot_.name() + ')',
            limitCoeff
        );

        if (potCorr == potNonOrthCorrection::current)
        {
            // Largest non-orthogonality: |k_f| = tan(angle) on the internal
            // and coupled faces (k_f = 0 on the other boundary faces)
            const surfaceVectorField& k = mesh_.nonOrthCorrectionVectors();

            scalar kMax = 0;
            if (k.primitiveField().size())
            {
                kMax = max(mag(k.primitiveField()));
            }
            forAll(k.boundaryField(), patchi)
            {
                const fvsPatchVectorField& kp = k.boundaryField()[patchi];
                if (kp.coupled() && kp.size())
                {
                    kMax = Foam::max(kMax, max(mag(kp)));
                }
            }
            reduce(kMax, maxOp<scalar>());

            const scalar maxNonOrth = radToDeg(Foam::atan(kMax));

            JnonOrthRelaxDefault_ = Foam::min(scalar(0.5), 1/(1 + sqr(kMax)));

            Info<< "onePhaseMHD: non-orthogonal correction of the face current"
                << " built from the cell current; largest non-orthogonality "
                << maxNonOrth << " deg, default nonOrthCurrentRelaxation "
                << JnonOrthRelaxDefault_ << endl;

            if (maxNonOrth > 39)
            {
                WarningInFunction
                    << "The largest non-orthogonality of the mesh, "
                    << maxNonOrth << " deg, is beyond 39 deg, the range in"
                    << " which the non-orthogonal correction of the face"
                    << " current was verified with any number of"
                    << " non-orthogonal correctors (in a 2-D duct: up to"
                    << " 60 deg with nNonOrthogonalCorrectors 1 or more)"
                    << endl;

                if (pimple_.nNonOrthCorr() < 1)
                {
                    WarningInFunction
                        << "nNonOrthogonalCorrectors 0 on a mesh beyond 39 deg:"
                        << " in a 2-D duct at 50-60 deg the coupled potential"
                        << " iteration diverged with any relaxation; use at"
                        << " least 1" << endl;
                }
            }

            // Restart from results without JnonOrth (e.g. of an older
            // version): start from the cell current of the restart fields
            if
            (
                mesh_.time().timeIndex() > 0
             && !IOobject("JnonOrth", mesh_.time().timeName(), mesh_)
                    .typeHeaderOk<volVectorField>(true)
            )
            {
                JnonOrth_ = sigma_*((U_ ^ B0_) - fvc::grad(Pot_));
                JnonOrth_.correctBoundaryConditions();

                Info<< "onePhaseMHD: JnonOrth not found, initialised from"
                    << " sigma*(U x B - grad(Pot))" << endl;
            }
        }
        else
        {
            JnonOrth_.writeOpt(IOobject::NO_WRITE);

            if (potCorr == potNonOrthCorrection::scheme)
            {
                WarningInFunction
                    << "The non-orthogonal correction of the potential"
                    << " Laplacian is neither corrected nor limited: the scheme"
                    << " keeps its own correction, from the Gauss gradient of"
                    << " Pot, which makes the solver unstable on"
                    << " non-orthogonal meshes" << endl;
            }
        }
    }

    // On a 2-D mesh, U x B0 can have a part along the empty direction only if
    // B0 has a part in the plane
    if (mag(emptyDirections_) > 0)
    {
        const scalar B0max = gMax(mag(B0_.primitiveField()));
        const scalar B0inPlane = gMax
        (
            mag
            (
                cmptMultiply
                (
                    B0_.primitiveField(),
                    vector::one - emptyDirections_
                )
            )
        );

        checkEmptyUxB_ = B0max > VSMALL && B0inPlane > 1e-6*B0max;
    }

    checkEmptyDirections();

    Info << endl;
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::onePhaseMHD::correctPhysics()
{
    residual_ = 0;
    energyResidual_ = 0;
    potResidual_ = 0;

    // A region loop (re)starts: the coupled conditions that relax their
    // neighbour potential start a new sequence
    restartPotRelaxation();

    // On a 2-D mesh the flow can develop a velocity, or a part of U x B0,
    // along the empty direction: warn once each
    checkEmptyDirections();

    // Optional, default false: the energy equation is solved on request
    const bool solveEnergy
    (
        pimple_.dict().getOrDefault<bool>("solveEnergy", false)
    );

    while (pimple_.loop())
    {
        correctElectrodynamics();
        correctFluidMechanics();
        if (solveEnergy)
            correctEnergy();
        Info<< endl;
    }
}

void Foam::solvers::onePhaseMHD::correctTightlyCoupledPhysics()
{
    energyResidual_ = 0;
    potResidual_ = 0;
    Info<< nl;
    // Optional, default false: the energy equation is solved on request
    const bool solveEnergy
    (
        pimple_.dict().getOrDefault<bool>("solveEnergy", false)
    );

    // Iterate the electric coupling with the neighbouring regions (e.g.
    // conducting walls) together with the thermal one. The PIMPLE loop is
    // over, so select the final-iteration solver settings (PotFinal) as for
    // the last potential solve of a time step.
    if (tightPotentialCoupling_)
    {
        const labelList nUpdates0
        (
            warnedNoNbrSolve_ ? labelList() : potRelaxationUpdates()
        );

        mesh_.data().setFinalIteration(true);
        correctElectrodynamics();
        mesh_.data().setFinalIteration(false);

        // A relaxed coupled patch advances once per neighbour solve: if it
        // did not, the neighbour did not solve its potential in the last
        // sweep, and the coupling is not iterated
        if (!warnedNoNbrSolve_)
        {
            const labelList nUpdates(potRelaxationUpdates());

            forAll(nUpdates, patchi)
            {
                if
                (
                    nUpdates[patchi] >= 0
                 && nUpdates[patchi] == nUpdates0[patchi]
                )
                {
                    WarningInFunction
                        << "Pot patch "
                        << Pot_.boundaryField()[patchi].patch().name()
                        << " of region " << mesh_.name() << " relaxes its"
                        << " neighbour potential, but the neighbour may not"
                        << " have solved its potential in the last sweep: set"
                        << " tightPotentialCoupling in the neighbour region"
                        << endl;
                    warnedNoNbrSolve_ = true;
                    break;
                }
            }
        }
    }

    if (solveEnergy)
        correctEnergy();

    Info<< nl;
}

void Foam::solvers::onePhaseMHD::correctFluidMechanics()
{      
    #include "UEqn.H"

    while (pimple_.correct())
    {
        #include "pEqn.H"
    }

    // After the pressure correctors, as in the other PIMPLE solvers (a
    // laminar model does nothing)
    if (pimple_.turbCorr())
    {
        turbulence_->correct();
    }
}

void Foam::solvers::onePhaseMHD::correctEnergy()
{
    #include "EEqn.H"
}

void Foam::solvers::onePhaseMHD::correctElectrodynamics()
{
    #include "PotEqn.H"
    #include "JnEqn.H"
    Info<< "Total current divergence error: " << gSum(mag(divJ_.primitiveField()) / sigma_.primitiveField()) << endl;
}

void Foam::solvers::onePhaseMHD::printContErr()
{
    dimensionedScalar totalMass = fvc::domainIntegrate(rho_);

    scalar sumLocalContErr =
        (fvc::domainIntegrate(mag(rho_ - thermo_.rho()))/totalMass).value();

    scalar globalContErr =
        (fvc::domainIntegrate(rho_ - thermo_.rho())/totalMass).value();

    cumulativeContErr_ += globalContErr;
 
    Info<< "time step continuity errors : sum local = " << sumLocalContErr
        << ", global = " << globalContErr
        << ", cumulative = " << cumulativeContErr_
        << endl;
}

scalar Foam::solvers::onePhaseMHD::maxDeltaT()
{
    scalar CoNum = 0.0;
    scalar meanCoNum = 0.0;
 
    {
        scalarField sumPhi
        (
            fvc::surfaceSum(mag(phi_))().primitiveField()/rho_.primitiveField()
        );
    
        CoNum = 0.5*gMax(sumPhi/mesh_.V().field())*mesh_.time().deltaTValue();
    
        meanCoNum =
            0.5*(gSum(sumPhi)/gSum(mesh_.V().field()))*mesh_.time().deltaTValue();
    }
 
    Info<< "Courant Number mean: " << meanCoNum
        << " max: " << CoNum << endl;


    scalar newDeltaT =
        mesh_.time().controlDict().getOrDefault<scalar>("maxDeltaT", GREAT);
    scalar maxCo = mesh_.time().controlDict().getOrDefault<scalar>("maxCo", 1.0);
    scalar maxDeltaTFact = maxCo/(CoNum + SMALL);
    scalar deltaTFact =  min(min(maxDeltaTFact, 1.0 + 0.1*maxDeltaTFact), 1.2);

    // Optional limit from the magnetic damping time tau = rho/(sigma |B0|^2):
    // deltaT*sigma*|B0|^2/rho <= maxMagneticDampingNumber
    const scalar maxDampingNumber =
        mesh_.time().controlDict().getOrDefault<scalar>
        (
            "maxMagneticDampingNumber",
            GREAT
        );

    if (maxDampingNumber <= 0)
    {
        FatalIOErrorInFunction(mesh_.time().controlDict())
            << "maxMagneticDampingNumber must be positive, not "
            << maxDampingNumber << exit(FatalIOError);
    }

    if (maxDampingNumber < GREAT)
    {
        const scalarField invTau
        (
            sigma_.primitiveField()*magSqr(B0_.primitiveField())
           /rho_.primitiveField()
        );
        const scalar maxInvTau = gMax(invTau);

        Info<< "Magnetic damping number max: "
            << maxInvTau*mesh_.time().deltaTValue() << endl;

        if (maxInvTau > SMALL)
        {
            newDeltaT = min(newDeltaT, maxDampingNumber/maxInvTau);
        }
    }

    return min(deltaTFact*mesh_.time().deltaTValue(),newDeltaT);

}

void Foam::solvers::onePhaseMHD::correctBaffleLessFields(){}

void Foam::solvers::onePhaseMHD::deformMesh(){}


