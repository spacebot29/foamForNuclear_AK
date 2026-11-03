/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2026 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2606                                                  |
|    Copyright 2011-2016 OpenFOAM Foundation, 2017-2026 OpenCFD Ltd.          |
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

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "tritiumTransport.H"
#include "tritiumArrhenius.H"
#include "tritiumGasSurfaceFvPatchScalarField.H"
#include "fvm.H"
#include "fvc.H"
#include "ddtScheme.H"
#include "patchWave.H"
#include "wallFvPatch.H"
#include "StringStream.H"
#include "fixedValueFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(tritiumTransport, 0);
    addToRunTimeSelectionTable(solver, tritiumTransport, dynamicFvMesh);
}
}


// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * //

namespace
{

// Which patches are accounted for in the balance calculation
bool balancePatch(const Foam::fvPatch& p)
{
    return !p.coupled() && !Foam::polyPatch::constraintType(p.type());
}


// Boundary faces keeping thermal and turbulent diffusion
// in the flux. Only fixed value and coupled patches do
bool fullFluxPatch(const Foam::fvPatchScalarField& Cp)
{
    return
        Cp.patch().coupled()
     || Foam::isA<Foam::fixedValueFvPatchScalarField>(Cp);
}


// Function to return the correct boundary types for the nut field
Foam::wordList turbulentViscosityPatchTypes(const Foam::fvMesh& mesh)
{
    using namespace Foam;

    wordList types
    (
        mesh.boundary().size(),
        fvPatchFieldBase::zeroGradientType()
    );

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& p = mesh.boundary()[patchi];

        if (polyPatch::constraintType(p.type()))
        {
            types[patchi] = p.type();
        }
        else if (isA<wallFvPatch>(p))
        {
            types[patchi] = fixedValueFvPatchScalarField::typeName;
        }
    }

    return types;
}

} // End anonymous namespace


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::solvers::tritiumTransport::readImplantation(const dictionary& dict)
{
    const word patchName(dict.get<word>("patch"));
    const label patchi = mesh_.boundaryMesh().findPatchID(patchName);

    if (patchi < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Unknown implantation patch " << patchName
            << " in region " << mesh_.name() << exit(FatalIOError);
    }

    implantationFlux_ = Function1<scalar>::New("flux", dict, &mesh_.thisDb());
    const scalar depth = dict.get<scalar>("depth");
    const scalar width = dict.get<scalar>("width");

    // Gaussian in the distance from the patch, scaled so that its volume
    // integral equals the patch area: the source then integrates to
    // flux*area atoms per second
    labelHashSet patchIDs;
    patchIDs.insert(patchi);
    const patchWave wave(mesh_, patchIDs, true);
    const scalarField& y = wave.distance();

    // The exponent is shifted by its minimum, which the normalisation
    // cancels: a profile thinner than the cells then falls in the cells
    // nearest to the depth instead of underflowing to zero
    const scalarField arg(sqr(y - depth)/(2*sqr(width)));
    const scalar argMin = gMin(arg);
    const scalarField profile(exp(-(arg - argMin)));


    // Throw waning if the implantation depth is less than the
    // first mesh cell center
    if (argMin > 2)
    {
        WarningInFunction
            << "The implantation profile of region " << mesh_.name()
            << " (depth " << depth << " m, width " << width << " m) is not"
            << " resolved by the mesh: the source is put in the cells"
            << " nearest to the depth. Refine the mesh near patch "
            << patchName << " to resolve it." << endl;
    }

    const scalar area = gSum(mesh_.magSf().boundaryField()[patchi]);
    const scalar integral = gSum(profile*mesh_.V());

    implantationProfile_ = profile*area/max(integral, VSMALL);
}


void Foam::solvers::tritiumTransport::openBalanceFile()
{
    if (!Pstream::master())
    {
        return;
    }

    const fileName dir
    (
        runTime_.globalPath()/"postProcessing"/mesh_.name()
       /runTime_.timeName()
    );
    mkDir(dir);
    balanceFile_.reset(new OFstream(dir/"tritiumBalance.dat"));

    OFstream& os = balanceFile_();
    os.precision(12);
    os  << "# Tritium balance of region " << mesh_.name() << nl
        << "# inventories [atoms], rates [atoms/s], pressures [Pa]" << nl
        << "# out_<patch>: flux leaving through the patch" << nl
        << "# release_<patch>, surface_<patch>: flux into the gas and atoms"
        << " held by a kinetic surface" << nl
        << "# into_<zone>, inventory_<zone>, release_<zone>: uptake by the"
        << " sub-scale structure of the zone, atoms it holds, flux it"
        << " releases to the outside" << nl
        << "# imbalance: residual of d(total)/dt = source - decay - out"
        << " - into,"
        << " relative to the largest term" << nl
        << "# Time\titerations\tmobile";

    forAll(traps_, i)
    {
        os  << "\tCt_" << traps_[i].name();
    }

    os  << "\ttotal\tsource\tdecay";

    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& p = mesh_.boundary()[patchi];
        if (balancePatch(p))
        {
            os  << "\tout_" << p.name();
        }
    }

    forAll(structures_, i)
    {
        os  << "\tinto_" << structures_[i].name();
    }

    os  << "\timbalance";

    for (const fvPatchScalarField& Cp : Cm_.boundaryField())
    {
        const auto* gasPtr = isA<tritiumGasSurfaceFvPatchScalarField>(Cp);
        if (gasPtr && gasPtr->hasEnclosure())
        {
            os  << "\tp_" << Cp.patch().name();
        }
    }

    for (const fvPatchScalarField& Cp : Cm_.boundaryField())
    {
        const auto* gasPtr = isA<tritiumGasSurfaceFvPatchScalarField>(Cp);
        if (gasPtr && gasPtr->storesAtoms())
        {
            os  << "\trelease_" << Cp.patch().name()
                << "\tsurface_" << Cp.patch().name();
        }
    }

    forAll(structures_, i)
    {
        os  << "\tinventory_" << structures_[i].name()
            << "\trelease_" << structures_[i].name();
    }

    os  << endl;
}


void Foam::solvers::tritiumTransport::updateDiffusivity()
{
    forAll(D_, celli)
    {
        D_[celli] =
            alpha_[celli]*tritium::arrhenius(D0_, ED_, T_[celli]);
    }

    forAll(D_.boundaryField(), patchi)
    {
        fvPatchScalarField& Dp = D_.boundaryFieldRef()[patchi];
        const fvPatchScalarField& Tp = T_.boundaryField()[patchi];
        const fvPatchScalarField& alphap = alpha_.boundaryField()[patchi];

        forAll(Dp, facei)
        {
            Dp[facei] =
                alphap[facei]*tritium::arrhenius(D0_, ED_, Tp[facei]);
        }
    }

    D_.correctBoundaryConditions();
}


void Foam::solvers::tritiumTransport::updateFluxPotential
(
    const surfaceScalarField& phiU
)
{
    // psi = 0 on the patches where the flow leaves
    // zeroGradient elsewhere
    wordList types
    (
        mesh_.boundary().size(),
        fvPatchFieldBase::zeroGradientType()
    );

    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& p = mesh_.boundary()[patchi];

        if (polyPatch::constraintType(p.type()))
        {
            types[patchi] = p.type();
        }
        else if (gSum(phiU.boundaryField()[patchi]) > 0)
        {
            types[patchi] = fixedValueFvPatchScalarField::typeName;
        }
    }

    if (fluxPotential_ && fluxPotential_().boundaryField().types() == types)
    {
        return;
    }

    fluxPotential_.reset
    (
        new volScalarField
        (
            IOobject
            (
                "fluxPotential",
                runTime_.timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar(dimArea/dimTime, Zero),
            types
        )
    );

    // The correction uses the face flux of the potential equation
    mesh_.setFluxRequired(fluxPotential_().name());
}


Foam::tmp<Foam::surfaceScalarField>
Foam::solvers::tritiumTransport::projectedFlux()
{
    // Flux, multiply U by alpha
    tmp<surfaceScalarField> tphi(fvc::flux(alpha_*U_()));

    // No flow through walls, whatever the boundary values of U
    forAll(mesh_.boundary(), patchi)
    {
        if (isA<wallFvPatch>(mesh_.boundary()[patchi]))
        {
            tphi.ref().boundaryFieldRef()[patchi] = Zero;
        }
    }

    updateFluxPotential(tphi());
    volScalarField& psi = fluxPotential_();

    fvScalarMatrix psiEqn
    (
        fvm::laplacian(psi) == fvc::div(tphi())
    );

    // Without an outflow patch nothing fixes psi: one reference cell, on
    // the first processor holding cells of the region
    label refProc = mesh_.nCells() ? Pstream::myProcNo() : Pstream::nProcs();
    reduce(refProc, minOp<label>());
    psiEqn.setReference(Pstream::myProcNo() == refProc ? 0 : -1, 0);

    // Solver settings from fvSolution if given, tight PCG otherwise
    const dictionary& solvers = mesh_.solutionDict().subOrEmptyDict("solvers");
    if (solvers.found(psi.name()))
    {
        psiEqn.solve(solvers.subDict(psi.name()));
    }
    else
    {
        dictionary controls;
        controls.add("solver", "PCG");
        controls.add("preconditioner", "DIC");
        controls.add("tolerance", 1e-12);
        controls.add("relTol", 0);
        psiEqn.solve(controls);
    }

    tphi.ref() -= psiEqn.flux();

    return tphi;
}


Foam::tmp<Foam::surfaceScalarField>
Foam::solvers::tritiumTransport::flowFlux()
{
    if (U_)
    {
        return projectedFlux();
    }

    return nullptr;
}


Foam::tmp<Foam::volScalarField>
Foam::solvers::tritiumTransport::diffusivity() const
{
    tmp<volScalarField> tDeff(D_ + alpha_*nut_/Sct_);

    volScalarField::Boundary& Deffb = tDeff.ref().boundaryFieldRef();
    forAll(Deffb, patchi)
    {
        if (!fullFluxPatch(Cm_.boundaryField()[patchi]))
        {
            Deffb[patchi] = D_.boundaryField()[patchi];
        }
    }

    return tDeff;
}


Foam::tmp<Foam::surfaceScalarField>
Foam::solvers::tritiumTransport::soretFlux() const
{
    if (Qstar_ == 0)
    {
        return nullptr;
    }

    // Drift velocity -D Q* grad(T) / (kB T^2), as a face flux
    const dimensionedScalar QbyKB(dimTemperature, Qstar_/tritium::kB);

    tmp<surfaceScalarField> tphi
    (
       -fvc::interpolate(D_*QbyKB/sqr(T_))
       *fvc::snGrad(T_)*mesh_.magSf()
    );

    surfaceScalarField::Boundary& phib = tphi.ref().boundaryFieldRef();
    forAll(phib, patchi)
    {
        if (!fullFluxPatch(Cm_.boundaryField()[patchi]))
        {
            phib[patchi] = Zero;
        }
    }

    return tphi;
}


Foam::tmp<Foam::scalarField>
Foam::solvers::tritiumTransport::sources() const
{
    auto tS = tmp<scalarField>::New(source_.primitiveField());
    scalarField& S = tS.ref();

    if (productionXS_ > 0)
    {
        S += productionXS_*neutronFlux_.primitiveField();
    }

    if (sourceScale_)
    {
        S *= sourceScale_->value(runTime_.timeOutputValue());
    }

    if (implantationFlux_)
    {
        S +=
            implantationFlux_->value(runTime_.timeOutputValue())
           *implantationProfile_;
    }

    return tS;
}


Foam::scalar Foam::solvers::tritiumTransport::solveMobile
(
    const scalar rDeltaT,
    const tmp<surfaceScalarField>& phi,
    const scalarField& S
)
{
    // Decay and trapping: implicit coefficient Sp, explicit source Su
    volScalarField::Internal Sp
    (
        IOobject
        (
            "tritiumSp",
            runTime_.timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        mesh_,
        dimensionedScalar(inv(dimTime), lambda_)
    );
    volScalarField::Internal Su
    (
        IOobject
        (
            "tritiumSu",
            runTime_.timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        mesh_,
        dimensionedScalar(dimless/dimVolume/dimTime, Zero)
    );
    Su.field() = S;

    // Decay and traps act in the medium, the fraction alpha of the cell;
    // the sources and the uptake of the structures are per cell volume
    const scalarField& alpha = alpha_.primitiveField();
    Sp.field() *= alpha;

    forAll(traps_, i)
    {
        traps_[i].addSink(Sp.field(), Su.field(), alpha, rDeltaT, lambda_);
    }

    forAll(structures_, i)
    {
        structures_[i].addSink(Sp.field(), Su.field());
    }

    fvScalarMatrix CmEqn
    (
        alpha_()*fvm::ddt(Cm_)
      - fvm::laplacian(diffusivity(), Cm_)
      + fvm::Sp(Sp, Cm_)
     ==
        Su
    );

    if (phi)
    {
        CmEqn += fvm::div(phi(), Cm_, "div(phi,Cm)");
    }

    return CmEqn.solve().initialResidual();
}


void Foam::solvers::tritiumTransport::flushBalance()
{
    if (balanceFile_ && !balanceLine_.empty())
    {
        balanceFile_() << balanceLine_.c_str() << endl;
    }
    balanceLine_.clear();
}


void Foam::solvers::tritiumTransport::writeBalance
(
    const scalar rDeltaT,
    const tmp<surfaceScalarField>& phi,
    const scalarField& S,
    const label nIter
)
{
    // Volume of the medium in every cell
    const scalarField V(alpha_.primitiveField()*mesh_.V().field());

    const scalar mobile = gSum(Cm_.primitiveField()*V);
    scalar total0 = gSum(Cm_.oldTime().primitiveField()*V);
    scalarList trapped(traps_.size());
    forAll(traps_, i)
    {
        const volScalarField& Ct = traps_[i].trapped();
        trapped[i] = gSum(Ct.primitiveField()*V);
        total0 += gSum(Ct.oldTime().primitiveField()*V);
    }
    const scalar total = mobile + sum(trapped);
    const scalar source = gSum(S*mesh_.V().field());
    const scalar decay = lambda_*total;

    // Diffusive plus convective flux leaving through each patch
    const volScalarField Deff(diffusivity());
    DynamicList<scalar> out;
    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& p = mesh_.boundary()[patchi];
        if (!balancePatch(p))
        {
            continue;
        }

        const fvPatchScalarField& Cp = Cm_.boundaryField()[patchi];
        scalar flux =
            gSum(-Deff.boundaryField()[patchi]*Cp.snGrad()*p.magSf());

        if (phi)
        {
            flux += gSum(phi().boundaryField()[patchi]*Cp);
        }

        out.push_back(flux);
    }

    // Uptake by the sub-scale structures, an outflow of the region
    scalarList into(structures_.size());
    forAll(structures_, i)
    {
        into[i] = structures_[i].uptake();
    }

    const scalar rate = (total - total0)*rDeltaT;
    const scalar residual = rate - (source - decay - sum(out) - sum(into));
    const scalar scale =
        max
        (
            max(mag(rate), mag(source)),
            max(mag(decay), sum(mag(out)) + sum(mag(into)))
        );
    const scalar imbalance = residual/max(scale, VSMALL);

    Info<< "tritiumTransport: " << nIter << " iterations, inventory "
        << total << ", balance error " << imbalance << endl;

    // Surfaces holding atoms (kinetic surfaces): release into the gas and
    // surface inventory; summed over the processors, so computed on all
    DynamicList<scalar> surfaceTerms;
    for (const fvPatchScalarField& Cp : Cm_.boundaryField())
    {
        const auto* gasPtr = isA<tritiumGasSurfaceFvPatchScalarField>(Cp);
        if (gasPtr && gasPtr->storesAtoms())
        {
            surfaceTerms.push_back(gasPtr->releaseRate());
            surfaceTerms.push_back(gasPtr->surfaceInventory());
        }
    }

    forAll(structures_, i)
    {
        surfaceTerms.push_back(structures_[i].inventory());
        surfaceTerms.push_back(structures_[i].release());
    }

    if (!balanceFile_)
    {
        return;
    }

    // A new time step: the line of the previous one is final
    if (balanceTimeIndex_ != runTime_.timeIndex())
    {
        flushBalance();
        balanceTimeIndex_ = runTime_.timeIndex();
    }

    OStringStream os;
    os.precision(balanceFile_().precision());
    os  << runTime_.value() << tab << nIter << tab << mobile;
    forAll(trapped, i)
    {
        os  << tab << trapped[i];
    }
    os  << tab << total << tab << source << tab << decay;
    forAll(out, i)
    {
        os  << tab << out[i];
    }
    forAll(into, i)
    {
        os  << tab << into[i];
    }
    os  << tab << imbalance;

    for (const fvPatchScalarField& Cp : Cm_.boundaryField())
    {
        const auto* gasPtr = isA<tritiumGasSurfaceFvPatchScalarField>(Cp);
        if (gasPtr && gasPtr->hasEnclosure())
        {
            os  << tab << gasPtr->pressure();
        }
    }

    for (const scalar s : surfaceTerms)
    {
        os  << tab << s;
    }

    balanceLine_ = os.str();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::tritiumTransport::tritiumTransport(dynamicFvMesh& mesh)
:
    solver(mesh),
    properties_
    (
        IOobject
        (
            tritium::propertiesName,
            runTime_.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    D0_(properties_.get<scalar>("D0")),
    ED_(properties_.get<scalar>("ED")),
    Qstar_(properties_.getOrDefault<scalar>("heatOfTransport", 0)),
    lambda_
    (
        properties_.getOrDefault<Switch>("decay", true)
      ? Foam::log(2.0)/(12.32*365.25*86400)
      : 0
    ),
    T_
    (
        IOobject
        (
            "T",
            runTime_.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),
    Cm_
    (
        IOobject
        (
            "Cm",
            runTime_.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),
    alpha_
    (
        IOobject
        (
            "alpha",
            runTime_.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        mesh,
        dimensionedScalar(dimless, 1),
        fvPatchFieldBase::zeroGradientType()
    ),
    D_
    (
        IOobject
        (
            "D",
            runTime_.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimArea/dimTime, Zero)
    ),
    traps_(),
    structures_(),
    source_
    (
        IOobject
        (
            "tritiumSource",
            runTime_.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless/dimVolume/dimTime, Zero)
    ),
    neutronFlux_
    (
        IOobject
        (
            "neutronFlux",
            runTime_.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(inv(dimArea*dimTime), Zero)
    ),
    productionXS_
    (
        properties_.getOrDefault<scalar>("productionCrossSection", 0)
    ),
    sourceScale_(nullptr),
    implantationFlux_(nullptr),
    implantationProfile_(),
    damageRate_
    (
        IOobject
        (
            "damageRate",
            runTime_.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(inv(dimTime), Zero)
    ),
    nut_
    (
        IOobject
        (
            "nut",
            runTime_.timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimViscosity, Zero),
        turbulentViscosityPatchTypes(mesh)
    ),
    Sct_(properties_.getOrDefault<scalar>("Sct", 0.85)),
    U_(nullptr),
    nOuter_
    (
        mesh.solutionDict().subOrEmptyDict("tritiumTransport")
            .getOrDefault<label>("nOuterCorrectors", 50)
    ),
    tolerance_
    (
        mesh.solutionDict().subOrEmptyDict("tritiumTransport")
            .getOrDefault<scalar>("tolerance", 1e-8)
    ),
    residual_(0),
    balanceFile_(nullptr),
    balanceLine_(),
    balanceTimeIndex_(-1)
{
    Info<< "tritiumTransport in region " << mesh.name() << nl
        << "    D0 " << D0_ << " ED " << ED_
        << ", heat of transport " << Qstar_
        << ", decay constant " << lambda_ << endl;

    // Traps, surfaces and sub-scale structures are advanced with implicit
    // Euler so the mobile equation must use the same scheme
    if (transient())
    {
        const word ddtType
        (
            fv::ddtScheme<scalar>::New
            (
                mesh,
                mesh.schemes().ddtScheme("ddt(" + Cm_.name() + ')')
            )().type()
        );

        if (ddtType != "Euler")
        {
            FatalErrorInFunction
                << "Region " << mesh.name() << " uses the ddt scheme "
                << ddtType << " for Cm; tritiumTransport needs Euler (or"
                << " steadyState)" << exit(FatalError);
        }
    }

    // Traps have one sub-dictionary per trap type
    const dictionary& trapsDict = properties_.subOrEmptyDict("traps");
    for (const entry& e : trapsDict)
    {
        if (e.isDict())
        {
            traps_.emplace_back(e.keyword(), e.dict(), mesh);
        }
    }

    // Sub-scale structures have one entry per cell zone,
    // same as the porousMedia approach
    const dictionary& structuresDict =
        properties_.subOrEmptyDict("subScaleStructures");
    for (const entry& e : structuresDict)
    {
        if (e.isDict())
        {
            structures_.push_back
            (
                subScaleStructure::New(e.keyword(), e.dict(), mesh)
            );
            Info<< "    sub-scale structure " << e.keyword() << " ("
                << structures_.last().type() << ")" << endl;
        }
    }

    // Volume fraction of the medium is 1 minus the volumeFraction
    scalarField structureFraction(mesh.nCells(), Zero);
    forAll(structures_, i)
    {
        structures_[i].addVolumeFraction(structureFraction);
    }
    alpha_.primitiveFieldRef() -= structureFraction;
    alpha_.correctBoundaryConditions();

    const scalar alphaMin = gMin(alpha_.primitiveField());
    if (alphaMin <= 0)
    {
        FatalErrorInFunction
            << "Region " << mesh.name() << ": the sub-scale structures fill"
            << " the whole volume of some cells (alpha " << alphaMin
            << "); their volume fractions must add up to less than one"
            << exit(FatalError);
    }

    forAll(structures_, i)
    {
        structures_[i].setAlpha(alpha_.primitiveField());
    }

    if (alphaMin < 1)
    {
        Info<< "    medium volume fraction alpha between " << alphaMin
            << " and "
            << gMax(alpha_.primitiveField()) << endl;
    }

    if (productionXS_ > 0)
    {
        Info<< "    production cross section " << productionXS_
            << " [1/m] times neutronFlux" << endl;
    }

    if (properties_.found("sourceScale"))
    {
        sourceScale_ =
            Function1<scalar>::New("sourceScale", properties_, &mesh.thisDb());
        Info<< "    volumetric sources scaled in time by sourceScale" << endl;
    }

    if (properties_.found("implantation"))
    {
        readImplantation(properties_.subDict("implantation"));
    }

    // Advection only if a velocity field is given in 0/ (possibly
    // overwritten by a mapping)
    IOobject Uio
    (
        "U",
        runTime_.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    );

    if (Uio.typeHeaderOk<volVectorField>(true))
    {
        U_.reset(new volVectorField(Uio, mesh));
        Info<< "    advection by the velocity field U" << endl;
    }

    // The input fields above are read from the start time only. They are
    // written with every output time, otherwise a restart from a later time
    // would silently run without them.
    for (volScalarField* f : {&source_, &neutronFlux_, &damageRate_, &nut_})
    {
        if (gMax(mag(f->primitiveField())()) > 0)
        {
            f->writeOpt(IOobject::AUTO_WRITE);
        }
    }
    if (U_)
    {
        U_->writeOpt(IOobject::AUTO_WRITE);
    }

    updateDiffusivity();
    openBalanceFile();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solvers::tritiumTransport::~tritiumTransport()
{
    flushBalance();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::solvers::tritiumTransport::maxDeltaT()
{
    return runTime_.controlDict().getOrDefault<scalar>("maxDeltaT", GREAT);
}


void Foam::solvers::tritiumTransport::correctPhysics()
{
    Info<< "Region: " << mesh_.name() << endl;

    // Zero in steady state: traps and densities go to local equilibrium
    const scalar rDeltaT = transient() ? 1/runTime_.deltaTValue() : 0;

    updateDiffusivity();

    // Molecular diffusivity, for the mass transfer to the structures
    const scalarField Dmolecular
    (
        D_.primitiveField()/alpha_.primitiveField()
    );

    forAll(traps_, i)
    {
        traps_[i].updateDensity(T_, damageRate_, rDeltaT);
    }

    // Flow and thermal diffusion both act as a face flux
    tmp<surfaceScalarField> phi(flowFlux());

    // Superficial speed of the medium (alpha times the interstitial
    // one), for the mass transfer to the sub-scale structures
    scalarField magU(mesh_.nCells(), Zero);
    if (structures_.size() && phi.valid())
    {
        magU = mag(fvc::reconstruct(phi()))().primitiveField();
    }

    tmp<surfaceScalarField> phiSoret(soretFlux());

    // Total flux is advection by fluid + Soret
    // If no fluid advection is mapped, then Soret
    // becomes the only flux contribution 
    
    if (phi.valid() && phiSoret.valid())
    {
        phi = phi() + phiSoret();
    }
    else if (phiSoret.valid())
    {
        phi = std::move(phiSoret);
    }

    const scalarField S(sources());

    label iter = 0;
    while (iter < nOuter_)
    {
        ++iter;
        const scalarField CmPrev(Cm_.primitiveField());

        forAll(traps_, i)
        {
            traps_[i].linearise(T_, CmPrev, rDeltaT, lambda_);
        }

        forAll(structures_, i)
        {
            structures_[i].linearise
            (
                CmPrev,
                T_.primitiveField(),
                magU,
                Dmolecular,
                rDeltaT,
                lambda_
            );
        }

        const scalar initialResidual = solveMobile(rDeltaT, phi, S);
        if (iter == 1)
        {
            residual_ = initialResidual;
        }

        forAll(traps_, i)
        {
            traps_[i].update(Cm_);
        }

        forAll(structures_, i)
        {
            structures_[i].update(Cm_.primitiveField());
        }

        scalar change =
            gMax(mag(Cm_.primitiveField() - CmPrev))
           /max(gMax(mag(Cm_.primitiveField())), VSMALL);

        // Boundary states (enclosure pressure, surface population) and the
        // sub-scale structures must have converged as well
        forAll(structures_, i)
        {
            change = max(change, structures_[i].change());
        }

        for (const fvPatchScalarField& Cp : Cm_.boundaryField())
        {
            const auto* gasPtr = isA<tritiumGasSurfaceFvPatchScalarField>(Cp);
            if (gasPtr)
            {
                change = max(change, gasPtr->change());
            }
        }

        if (change < tolerance_)
        {
            break;
        }
    }

    writeBalance(rDeltaT, phi, S, iter);
}


Foam::scalar Foam::solvers::tritiumTransport::getResidual()
{
    return residual_;
}


// ************************************************************************* //
