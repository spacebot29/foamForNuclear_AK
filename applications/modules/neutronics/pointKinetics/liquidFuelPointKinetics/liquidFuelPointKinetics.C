/*--------------------------------------------------------------------------*\
|       ______ ______ _   __    |                                            |
|      / ____// ____// | / /    | foamForNuclear                             |
|     / /_   / /_   /  |/ /     | Website: https://gitlab.com/foamForNuclear |
|    / __/  / __/  / /|  /      |                                            |
|   /_/    /_/    /_/ |_/       |                                            |
|  Copyright (C) 2015 - 2022 EPFL                                            |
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

#include "liquidFuelPointKinetics.H"
#include "precursorTransportEqn.H"
#include "zoneMask.H"
#include "fvc.H"
#include "fvm.H"
#include "fvMatrices.H"
#include "emptyFvPatch.H"
#include "OStringStream.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

//- Value of a pseudo time stepping parameter for each of nGroups delayed
//  groups: the entries of the list keyword listKey of dict for the groups
//  that the list reaches, deflt for the other groups and without the list
template<class Type>
Foam::List<Type> perGroupValues
(
    const Foam::dictionary& dict,
    const Foam::word& listKey,
    const Foam::label nGroups,
    const Type& deflt
)
{
    Foam::List<Type> values(nGroups, deflt);

    if (dict.found(listKey))
    {
        const Foam::List<Type> entries
        (
            dict.getOrDefault<Foam::List<Type>>
            (
                listKey,
                Foam::List<Type>(nGroups, deflt)
            )
        );
        for (Foam::label i = 0; i < nGroups; i++)
        {
            values[i] = (i < entries.size() ? entries[i] : deflt);
        }
    }

    return values;
}

} // End anonymous namespace


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::neutronicsModels::liquidFuelPointKinetics::sourceShape() const
{
    return isFuel_*initOneGroupFluxN_;
}


Foam::tmp<Foam::volScalarField>
Foam::neutronicsModels::liquidFuelPointKinetics::precursorSource
(
    const volScalarField& shape,
    const label precI,
    const prkeIntegrator& prke
) const
{
    return
        shape
       *dimensionedScalar("", dimPower, prke.fissionPower())
       *prke.betas()[precI]
       /dimensionedScalar("", dimTime, prke.promptGenerationTime());
}


Foam::tmp<Foam::surfaceScalarField>
Foam::neutronicsModels::liquidFuelPointKinetics::faceDiffusivity
(
    const liquidFuelTransport& transport
)
{
    return
        fvc::interpolate(transport.alpha())
       *fvc::interpolate(transport.diffCoeffPrec());
}


Foam::scalar Foam::neutronicsModels::liquidFuelPointKinetics::weightedPrecursor
(
    const label precI
) const
{
    return
        fvc::domainIntegrate
        (
            initOneGroupFluxN_*precPK_[precI]
        ).value()/domainIntegratedInitOneGroupFluxN_;
}


Foam::string Foam::neutronicsModels::liquidFuelPointKinetics::meshDifference
(
    const fvMesh& fluidMesh
) const
{
    if (fluidMesh.nCells() != mesh_.nCells())
    {
        return
            Foam::name(fluidMesh.nCells()) + " cells in " + fluidMesh.name()
          + ", " + Foam::name(mesh_.nCells()) + " in " + mesh_.name();
    }

    if (fluidMesh.nInternalFaces() != mesh_.nInternalFaces())
    {
        return
            Foam::name(fluidMesh.nInternalFaces()) + " internal faces in "
          + fluidMesh.name() + ", " + Foam::name(mesh_.nInternalFaces())
          + " in " + mesh_.name();
    }

    // Owner and neighbour cells of the internal faces: the face numbering
    if
    (
        fluidMesh.owner() != mesh_.owner()
     || fluidMesh.neighbour() != mesh_.neighbour()
    )
    {
        return "the internal faces join other cells (owner, neighbour)";
    }

    // Boundary patches: names and cells (processor patches included).
    // Patches of other types with the same faces (wall in one region,
    // patch or empty in the other) are accepted; updatePrecursorFlux()
    // copies the pairs whose patch fields have the same size
    const polyBoundaryMesh& fluidPatches = fluidMesh.boundaryMesh();
    const polyBoundaryMesh& patches = mesh_.boundaryMesh();

    if (fluidPatches.size() != patches.size())
    {
        return
            Foam::name(fluidPatches.size()) + " boundary patches in "
          + fluidMesh.name() + ", " + Foam::name(patches.size()) + " in "
          + mesh_.name();
    }

    for (const polyPatch& fluidPatch : fluidPatches)
    {
        const label patchi = patches.findPatchID(fluidPatch.name());

        if
        (
            patchi == -1
         || patches[patchi].faceCells() != fluidPatch.faceCells()
        )
        {
            return
                "boundary patch " + fluidPatch.name() + " of "
              + fluidMesh.name() + " has no patch with the same faces in "
              + mesh_.name();
        }
    }

    // Cell centres: the same numbering on another part of the domain (a
    // processor of another decomposition) has the same topology
    const vectorField& fluidCentres = fluidMesh.cellCentres();
    const vectorField& centres = mesh_.cellCentres();
    const scalarField& volumes = mesh_.cellVolumes();

    forAll(centres, celli)
    {
        if
        (
            mag(fluidCentres[celli] - centres[celli])
          > 1e-6*Foam::cbrt(volumes[celli])
        )
        {
            OStringStream os;
            os  << "the centres of cell " << celli << " differ: "
                << fluidCentres[celli] << " m in " << fluidMesh.name()
                << ", " << centres[celli] << " m in " << mesh_.name();
            return os.str();
        }
    }

    return string();
}


void Foam::neutronicsModels::liquidFuelPointKinetics::selectFluxPath()
{
    // The same on every processor: the fluid region and its alphaPhi are
    // registered by its solver on all processors or on none
    string reason;

    if (!mesh_.time().foundObject<fvMesh>(fluidRegionName_))
    {
        reason =
            "region '" + fluidRegionName_ + "' not found in object registry";
    }
    else
    {
        const fvMesh& fluidMesh =
            mesh_.time().lookupObject<fvMesh>(fluidRegionName_);

        if (!fluidMesh.foundObject<surfaceScalarField>("alphaPhi"))
        {
            reason =
                "field 'alphaPhi' not found on region '"
              + fluidRegionName_ + "'";
        }
        else
        {
            // Local comparison, then one decision for all processors
            List<string> differences(Pstream::nProcs());
            differences[Pstream::myProcNo()] = meshDifference(fluidMesh);
            Pstream::gatherList(differences);

            label nDiffer = 0;
            forAll(differences, proci)
            {
                if (!differences[proci].empty())
                {
                    if (nDiffer == 0)
                    {
                        reason =
                            (
                                Pstream::parRun()
                              ? "processor " + Foam::name(proci) + ": "
                              : string()
                            )
                          + differences[proci];
                    }
                    nDiffer++;
                }
            }

            // Only the master holds the gathered list
            copyAlphaPhi_ = returnReduceAnd(nDiffer == 0);

            if (!copyAlphaPhi_ && Pstream::parRun())
            {
                reason =
                    "the meshes of " + fluidRegionName_ + " and "
                  + mesh_.name() + " differ on " + Foam::name(nDiffer)
                  + " of " + Foam::name(Pstream::nProcs()) + " processors; "
                  + reason;
            }
        }
    }

    if (copyAlphaPhi_)
    {
        Info<< "updatePrecursorFlux: copied conservative flux from '"
            << fluidRegionName_ << "', whose mesh is identical to that of "
            << mesh_.name() << " (cells, faces, patches and cell centres"
            << (Pstream::parRun() ? ", on every processor" : "") << "), "
            << returnReduce(mesh_.nInternalFaces(), sumOp<label>())
            << " internal faces" << endl;

        // Patches empty in one region only get no fuel flux in the copy
        // (updatePrecursorFlux()); the patch types are the same on every
        // processor
        const fvMesh& fluidMesh =
            mesh_.time().lookupObject<fvMesh>(fluidRegionName_);

        for (const fvPatch& fluidPatch : fluidMesh.boundary())
        {
            const fvPatch& patch =
                mesh_.boundary()
                [
                    mesh_.boundaryMesh().findPatchID(fluidPatch.name())
                ];

            const bool fluidEmpty = isA<emptyFvPatch>(fluidPatch);

            if (fluidEmpty != bool(isA<emptyFvPatch>(patch)))
            {
                Info<< "updatePrecursorFlux: no fuel flux through boundary "
                    << "patch " << fluidPatch.name() << ", which is "
                    << fluidPatch.type() << " in " << fluidRegionName_
                    << " and " << patch.type() << " in " << mesh_.name()
                    << endl;
            }
        }
    }
    else
    {
        Info<< "updatePrecursorFlux: falling back to fvc::flux(U*alpha) ("
            << reason.c_str() << ") -- this message will not repeat."
            << endl;
    }

    fluxPathSelected_ = true;
}


void Foam::neutronicsModels::liquidFuelPointKinetics::updatePrecursorFlux
(
    liquidFuelTransport& transport
)
{
    // fvc::flux(U*alpha) is not divergence-free, since U is reconstructed
    // from the fluid face flux. When the fluid mesh is this mesh, the fluid
    // alphaPhi is copied face by face instead (selectFluxPath(), at the
    // first call)
    if (!fluxPathSelected_)
    {
        selectFluxPath();
    }

    if (!copyAlphaPhi_)
    {
        transport.correctFlux();
        return;
    }

    const fvMesh& fluidMesh =
        mesh_.time().lookupObject<fvMesh>(fluidRegionName_);
    const surfaceScalarField& alphaPhiFluid =
        fluidMesh.lookupObject<surfaceScalarField>("alphaPhi");

    surfaceScalarField& phiNeu = transport.phiRef();

    // Internal faces, copied by index
    phiNeu.primitiveFieldRef() = alphaPhiFluid.primitiveField();

    // Boundary patches, matched by name. A patch empty in one region only
    // has patch fields of different sizes: no fuel flux through its faces
    // (nothing to set on an empty neutronics patch; zero on a neutronics
    // patch whose fluid patch is empty)
    surfaceScalarField::Boundary& phiBf = phiNeu.boundaryFieldRef();
    const surfaceScalarField::Boundary& alphaPhiBf =
        alphaPhiFluid.boundaryField();

    forAll(alphaPhiBf, patchi)
    {
        const label neuPatchi =
            mesh_.boundaryMesh().findPatchID
            (
                fluidMesh.boundary()[patchi].name()
            );

        if (phiBf[neuPatchi].size() == alphaPhiBf[patchi].size())
        {
            phiBf[neuPatchi] == alphaPhiBf[patchi];
        }
        else
        {
            phiBf[neuPatchi] == scalar(0);
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::liquidFuelPointKinetics::liquidFuelPointKinetics
(
    const fvMesh& mesh,
    const dictionary& nuclearData,
    const dictionary& neutronicsProperties,
    const word& fluidRegionName,
    const volScalarField& oneGroupFlux,
    const volScalarField& defaultPrec,
    const label nDelayedGroups
)
:
    mesh_(mesh),
    fluidRegionName_(fluidRegionName),
    ScNo_(neutronicsProperties.getOrDefault<scalar>("ScNo", 1.0)),
    initPrecursors_
    (
        neutronicsProperties.getOrDefault<bool>
        (
            "initPrecursorsLiquidFuel",
            false
        )
    ),
    pseudoTimeSteps_(),
    pseudoTimeStepSizes_(),
    pseudoTimeRelaxations_(),
    initialised_(false),
    iterationLimitWarned_(false),
    fluxPathSelected_(false),
    copyAlphaPhi_(false),
    isFuel_
    (
        IOobject
        (
            "pointKinetics.isFuel_",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless, 0)
    ),
    initOneGroupFlux_
    (
        IOobject
        (
            "initOneGroupFlux",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        oneGroupFlux
    ),
    initOneGroupFluxN_
    (
        IOobject
        (
            "initOneGroupFluxN",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        initOneGroupFlux_/fvc::domainIntegrate(initOneGroupFlux_)
    ),
    domainIntegratedInitOneGroupFluxN_
    (
        fvc::domainIntegrate(sqr(initOneGroupFluxN_)).value()
    ),
    precPK_(nDelayedGroups),
    precPKStar_(nDelayedGroups),
    weightedPrecursors_(nDelayedGroups, 0.0),
    beta_(0.0)
{
    Info<< "Point kinetics with liquid fuel:" << nl
        << tab << "Schmidt number: " << ScNo_ << nl
        << tab << "Initialize precursor: "
        << (initPrecursors_ ? "true" : "false") << nl
        << endl;

    //  Cells of the precursor source: those of fuelZones, all cells without
    //  zones
    setZoneMask
    (
        mesh_,
        nuclearData.getOrDefault<wordList>("fuelZones", wordList()),
        isFuel_
    );

    //  Precursor powers per total and per fuel volume, in the units of
    //  power for point kinetics
    forAll(precPK_, precI)
    {
        precPK_.set
        (
            precI,
            new volScalarField
            (
                IOobject
                (
                    "precPK"+Foam::name(precI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                defaultPrec
            )
        );
        precPK_[precI].dimensions().reset(defaultPrec.dimensions()*dimPower);
        precPKStar_.set
        (
            precI,
            new volScalarField
            (
                IOobject
                (
                    "precPKStar"+Foam::name(precI),
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                defaultPrec
            )
        );
        precPKStar_[precI].dimensions().reset
        (
            defaultPrec.dimensions()*dimPower
        );
    }

    //  Per-precursor pseudo time stepping parameters: the List entries,
    //  the single value for the groups a List does not reach or without a
    //  List
    const int defaultSteps
    (
        nuclearData.getOrDefault<int>("pseudoTimeSteps", 0)
    );
    const scalar defaultDt
    (
        nuclearData.getOrDefault<scalar>("pseudoTimeStepSize", 1.0)
    );
    const scalar defaultRelax
    (
        nuclearData.getOrDefault<scalar>("pseudoTimeRelaxation", 1.0)
    );

    pseudoTimeSteps_ = perGroupValues<label>
    (
        nuclearData,
        "pseudoTimeStepsList",
        nDelayedGroups,
        defaultSteps
    );
    pseudoTimeStepSizes_ = perGroupValues<scalar>
    (
        nuclearData,
        "pseudoTimeStepSizeList",
        nDelayedGroups,
        defaultDt
    );
    pseudoTimeRelaxations_ = perGroupValues<scalar>
    (
        nuclearData,
        "pseudoTimeRelaxationList",
        nDelayedGroups,
        defaultRelax
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::neutronicsModels::liquidFuelPointKinetics::setInitOneGroupFlux
(
    const volScalarField& oneGroupFlux
)
{
    initOneGroupFlux_ = oneGroupFlux;
    normaliseInitOneGroupFlux();
}


void Foam::neutronicsModels::liquidFuelPointKinetics::
normaliseInitOneGroupFlux()
{
    initOneGroupFluxN_ =
        initOneGroupFlux_/fvc::domainIntegrate(initOneGroupFlux_);

    //  Weight normalisation consistent with a precursor source restricted
    //  to the fuel zones
    domainIntegratedInitOneGroupFluxN_ =
        fvc::domainIntegrate(isFuel_*sqr(initOneGroupFluxN_)).value();
}


void Foam::neutronicsModels::liquidFuelPointKinetics::updateTransport
(
    liquidFuelTransport& transport,
    const volScalarField& rhoCool
)
{
    transport.correctDiffusivity(ScNo_, rhoCool);
    updatePrecursorFlux(transport);
}


void Foam::neutronicsModels::liquidFuelPointKinetics::initialise
(
    const liquidFuelTransport& transport,
    const prkeIntegrator& prke
)
{
    // Liquid-fuel fields of the precursor equations below
    const volScalarField& alpha = transport.alpha();
    const surfaceScalarField& phi = transport.phi();

    const label delayedGroups(prke.nDelayedGroups());
    const scalarList& lambdas(prke.lambdas());

    // Determine maximum number of iterations among precursors
    label maxPseudo(0);
    for (label i = 0; i < pseudoTimeSteps_.size(); ++i)
    {
        maxPseudo = max(maxPseudo, pseudoTimeSteps_[i]);
    }

    // Terms of the precursor equations that are the same for all groups
    // and pseudo time steps: continuity coefficient, face diffusivity and
    // source shape
    const tmp<volScalarField> tcontinuity(fvc::div(phi));
    const tmp<surfaceScalarField> tdiffusivity(faceDiffusivity(transport));
    const tmp<volScalarField> tshape(sourceShape());

    if (maxPseudo > 0)
    {
        scalarList finalPseudoResiduals(delayedGroups, -1.0);

        Info<< "Pseudo time stepping initialization for precursors:"
            << nl
            << "  Max iterations: " << maxPseudo << nl
            << "  Per-group iterations: ";
        forAll(pseudoTimeSteps_, i)
        {
            Info<< pseudoTimeSteps_[i] << " ";
        }
        Info<< nl << "  Per-group dt: ";
        forAll(pseudoTimeStepSizes_, i)
        {
            Info<< pseudoTimeStepSizes_[i] << " ";
        }
        Info<< nl << "  Per-group relaxation: ";
        forAll(pseudoTimeRelaxations_, i)
        {
            Info<< pseudoTimeRelaxations_[i] << " ";
        }
        Info<< endl;

        // Store old values for relaxation
        PtrList<volScalarField> precPKStarOld(delayedGroups);
        forAll(precPK_, precI)
        {
            precPKStarOld.set
            (
                precI,
                new volScalarField(precPKStar_[precI])
            );
        }

        // Pseudo time stepping loop up to max across groups. Each group
        // only participates for its configured number of iterations
        for (int pseudoIter = 0; pseudoIter < maxPseudo; ++pseudoIter)
        {
            forAll(precPK_, precI)
            {
                if (pseudoIter >= pseudoTimeSteps_[precI])
                {
                    continue;
                }

                scalar pseudoDt = pseudoTimeStepSizes_[precI];

                // Continuity correction for non-conservative phi_ (see
                // updatePrecursorFlux()). Implicit (Sp) to keep the matrix
                // diagonally dominant with upwind. alpha is fixed here, so
                // no ddt(alpha) term.
                fvMatrix<scalar> precEq
                (
                    precursorTransportEqn
                    (
                        precPKStar_[precI],
                        tmp<volScalarField>(),
                        dimensionedScalar
                        (
                            "",
                            dimless/dimTime,
                            1.0/pseudoDt
                        )*alpha
                      + dimensionedScalar
                        (
                            "",
                            dimless/dimTime,
                            lambdas[precI]
                        )*alpha,
                        precursorSource(tshape(), precI, prke),
                        phi,
                        "div(phi_,precStar_)",
                        tmp<volScalarField>(tcontinuity()),
                        tmp<surfaceScalarField>(tdiffusivity())
                    )
                );

                // Add the source term from previous iteration:
                // (1/pseudoDt)*alpha*precPKStarOld
                precEq.source() +=
                    (1.0/pseudoDt)*alpha.internalField()
                   *precPKStarOld[precI].internalField()
                   *precPKStar_[precI].mesh().V();

                precEq.solve();

                // Apply per-group relaxation if specified
                if (pseudoTimeRelaxations_[precI] < 1.0)
                {
                    precPKStar_[precI] =
                        pseudoTimeRelaxations_[precI]*precPKStar_[precI]
                      + (1.0 - pseudoTimeRelaxations_[precI])
                       *precPKStarOld[precI];
                }

                // Store per-group ending residual to guide pseudo-time
                // tuning
                scalar pseudoDenom =
                    fvc::domainIntegrate(mag(precPKStarOld[precI])).value()
                  + SMALL;
                scalar pseudoNumer =
                    fvc::domainIntegrate
                    (
                        mag(precPKStar_[precI] - precPKStarOld[precI])
                    ).value();
                finalPseudoResiduals[precI] = pseudoNumer/pseudoDenom;

                // Update old for next pseudo iteration
                precPKStarOld[precI] = precPKStar_[precI];
            }

            if
            (
                pseudoIter % max(1, maxPseudo/10) == 0
             || pseudoIter == maxPseudo - 1
            )
            {
                Info<< "  Pseudo time step " << (pseudoIter + 1)
                    << " / " << maxPseudo << endl;
            }
        }

        Info<< "Initialization complete." << nl
            << "  Final residuals by precursor group:" << nl;
        forAll(finalPseudoResiduals, i)
        {
            if (finalPseudoResiduals[i] < 0.0)
            {
                Info<< "    group " << i
                    << ": not solved (pseudoTimeSteps = 0)" << nl;
            }
            else
            {
                Info<< "    group " << i << ": "
                    << finalPseudoResiduals[i] << nl;
            }
        }
        Info<< endl;
    }
    else
    {
        // If pseudoTimeSteps = 0, do steady state
        Info<< "Using standard steady-state solver for precursor "
            << "initialization" << nl
            << endl;

        forAll(precPK_, precI)
        {
            // Continuity correction, as above. Must be implicit: this is a
            // single solve, so an explicit part would be evaluated from the
            // initial guess.
            fvMatrix<scalar> precEq
            (
                precursorTransportEqn
                (
                    precPKStar_[precI],
                    tmp<volScalarField>(),
                    dimensionedScalar
                    (
                        "",
                        dimless/dimTime,
                        lambdas[precI]
                    )*alpha,
                    precursorSource(tshape(), precI, prke),
                    phi,
                    "div(phi_,precStar_)",
                    tmp<volScalarField>(tcontinuity()),
                    tmp<surfaceScalarField>(tdiffusivity())
                )
            );
            precEq.solve();
            precPKStar_[precI].storePrevIter();
        }
    }

    initialised_ = true;
}


void Foam::neutronicsModels::liquidFuelPointKinetics::correctBeta
(
    const volScalarField& alpha,
    const prkeIntegrator& prke
)
{
    const scalarList& lambdas(prke.lambdas());
    const scalar promptGenerationTime(prke.promptGenerationTime());

    // Calc beta for liquid fuel
    beta_ *= 0.0;
    forAll(precPKStar_, precI)
    {
        // Convert to precs per total volume
        precPK_[precI] = precPKStar_[precI]*alpha;
        precPK_[precI].correctBoundaryConditions();

        weightedPrecursors_[precI] = weightedPrecursor(precI);

        beta_ +=
            weightedPrecursors_[precI]*lambdas[precI]*promptGenerationTime
           /prke.fissionPowerOld();
    }
}


Foam::scalar Foam::neutronicsModels::liquidFuelPointKinetics::solveTransient
(
    const liquidFuelTransport& transport,
    prkeIntegrator& prke,
    const scalar dt,
    const scalar rho,
    const scalar zeta,
    const scalar source,
    const scalar residual,
    const label maxIterations
)
{
    // Liquid-fuel fields of the precursor equations below
    const volScalarField& alpha = transport.alpha();
    const surfaceScalarField& phi = transport.phi();

    const scalarList& lambdas(prke.lambdas());

    // Terms of the precursor equations that are the same for all groups
    // and iterations of the call: continuity coefficient (with ddt(alpha)),
    // face diffusivity and source shape
    const tmp<volScalarField> tcontinuity(fvc::ddt(alpha) + fvc::div(phi));
    const tmp<surfaceScalarField> tdiffusivity(faceDiffusivity(transport));
    const tmp<volScalarField> tshape(sourceShape());

    // Iterate precursors and power till sufficiently small prec residual
    int neutroIter = 0;
    scalar neutroResidual = 0.0;

    // Largest initial residual of the iterations, returned to the solver
    scalar largestResidual = 0.0;

    do
    {
        Info<< "Neutron iteration no:  " << neutroIter << nl << endl;

        // Solve for precursors
        neutroResidual = 0.0;

        forAll(precPK_, precI)
        {
            // Solve precursors
            // Continuity correction, including ddt(alpha). Combined with
            // fvm::ddt(alpha, C) this gives alpha*ddt(C), as in
            // boundedDdtScheme.
            fvMatrix<scalar> precEq
            (
                precursorTransportEqn
                (
                    precPKStar_[precI],
                    alpha,
                    dimensionedScalar("", dimless/dimTime, lambdas[precI])
                   *alpha,
                    precursorSource(tshape(), precI, prke),
                    phi,
                    "div(phi_,precStar_)",
                    tmp<volScalarField>(tcontinuity()),
                    tmp<surfaceScalarField>(tdiffusivity())
                )
            );

            scalar initRes = precEq.solve().max().initialResidual();
            neutroResidual = max(neutroResidual, initRes);
            largestResidual = max(largestResidual, initRes);

            // Convert to precs per total volume
            precPK_[precI] = precPKStar_[precI]*alpha;
            precPK_[precI].correctBoundaryConditions();

            // Calculate weighted precursors to be fed to power equation
            weightedPrecursors_[precI] = weightedPrecursor(precI);
        }

        // Calc power
        prke.advanceLiquidFuel(dt, rho, zeta, source, weightedPrecursors_);

        Info<< "Intermediate Fission Power for the next iteration in the "
            << "precursors equation[W] =  " << prke.fissionPower() << nl
            << endl;

        neutroIter++;

        // Some info on iterations
        Info<< "neutroResidual (neutroIter: " << neutroIter << "): "
            << neutroResidual << endl;
    }
    while
    (
        (neutroResidual > residual)
     && (neutroIter < maxIterations)
    );

    // Stopped by the iteration limit: a warning the first time, one line
    // at each later call that reaches it (each sweep of a coupling loop)
    if (neutroResidual > residual)
    {
        if (!iterationLimitWarned_)
        {
            WarningInFunction
                << "The liquid-fuel point-kinetics iterations stopped at"
                << " maxNeutronIterations " << maxIterations << " at time "
                << mesh_.time().timeName() << " with the largest initial"
                << " residual of the precursor equations " << neutroResidual
                << ", above neutronIterationResidual " << residual
                << " (neutronTransport of fvSolution). Increase"
                << " maxNeutronIterations or reduce deltaT, or set"
                << " neutronIterationResidual above the tolerance of the"
                << " solver of precPKStar<k> in fvSolution (a linear solve"
                << " whose initial residual is below that tolerance does no"
                << " iteration, so the residual cannot fall under it). Later"
                << " solves that reach the limit (each sweep of a coupling"
                << " loop) print one line each" << endl;

            iterationLimitWarned_ = true;
        }
        else
        {
            Info<< "Liquid-fuel point kinetics: maxNeutronIterations "
                << maxIterations << " reached at time "
                << mesh_.time().timeName() << ", residual "
                << neutroResidual << endl;
        }
    }

    return largestResidual;
}


// ************************************************************************* //
