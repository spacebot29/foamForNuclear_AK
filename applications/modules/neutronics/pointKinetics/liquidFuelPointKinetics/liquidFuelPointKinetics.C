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
#include "fvc.H"
#include "fvm.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::neutronicsModels::liquidFuelPointKinetics::precursorSource
(
    const label precI,
    const prkeIntegrator& prke
) const
{
    return
        isFuel_*initOneGroupFluxN_
       *dimensionedScalar("", dimPower, prke.fissionPower())
       *prke.betas()[precI]
       /dimensionedScalar("", dimTime, prke.promptGenerationTime());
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


void Foam::neutronicsModels::liquidFuelPointKinetics::updatePrecursorFlux
(
    liquidFuelTransport& transport
)
{
    // fvc::flux(U*alpha) is not divergence-free, since U is reconstructed
    // from the fluid face flux. If the fluid mesh matches the first cells
    // and internal faces of this mesh index for index, copy the fluid
    // alphaPhi directly. Otherwise fall back to fvc::flux(U*alpha).
    //
    // The chosen path is logged once per run.

    bool gotConservativeFlux = false;
    word fallbackReason = "not attempted";

    const word& fluidRegionName(fluidRegionName_);

    if (!mesh_.time().foundObject<fvMesh>(fluidRegionName))
    {
        fallbackReason =
            "region '" + fluidRegionName + "' not found in object registry";
    }
    else
    {
        const fvMesh& fluidMesh =
            mesh_.time().lookupObject<fvMesh>(fluidRegionName);

        if (!fluidMesh.foundObject<surfaceScalarField>("alphaPhi"))
        {
            fallbackReason =
                "field 'alphaPhi' not found on region '"
              + fluidRegionName + "'";
        }
        else if (fluidMesh.nCells() > mesh_.nCells())
        {
            fallbackReason =
                "fluid mesh has more cells (" + Foam::name(fluidMesh.nCells())
              + ") than this mesh (" + Foam::name(mesh_.nCells()) + ")";
        }
        else if (fluidMesh.nInternalFaces() > mesh_.nInternalFaces())
        {
            fallbackReason =
                "fluid mesh has more internal faces ("
              + Foam::name(fluidMesh.nInternalFaces())
              + ") than this mesh ("
              + Foam::name(mesh_.nInternalFaces()) + ")";
        }
        else
        {
            // Check that the fluid mesh volume equals the volume of the
            // first fluidMesh.nCells() cells of this mesh. This does not
            // check cell or face ordering.
            const scalarField& fluidV = fluidMesh.V();
            const scalarField& neuV = mesh_.V();

            scalar fluidVol = 0;
            forAll(fluidV, celli)
            {
                fluidVol += fluidV[celli];
            }

            scalar leadingVol = 0;
            for (label celli = 0; celli < fluidMesh.nCells(); celli++)
            {
                leadingVol += neuV[celli];
            }

            if (!fluxPathLogged_)
            {
                Info << "updatePrecursorFlux: fluidVol=" << fluidVol
                     << " leadingVol=" << leadingVol
                     << " relDiff=" << mag(fluidVol - leadingVol)/fluidVol
                     << endl;
            }

            if (mag(fluidVol - leadingVol) >= 1e-6*fluidVol)
            {
                fallbackReason =
                    "volume checksum mismatch (fluidVol=" + Foam::name(fluidVol)
                  + ", leadingVol=" + Foam::name(leadingVol) + ")";
            }
            else
            {
                const surfaceScalarField& alphaPhiFluid =
                    fluidMesh.lookupObject<surfaceScalarField>("alphaPhi");

                surfaceScalarField& phiNeu = transport.phiRef();

                // Internal faces, copied by index
                scalarField& phiIn = phiNeu.primitiveFieldRef();
                const scalarField& alphaPhiIn =
                    alphaPhiFluid.primitiveField();

                forAll(alphaPhiIn, facei)
                {
                    phiIn[facei] = alphaPhiIn[facei];
                }

                // Boundary patches, matched by name and size
                surfaceScalarField::Boundary& phiBf =
                    phiNeu.boundaryFieldRef();
                const surfaceScalarField::Boundary& alphaPhiBf =
                    alphaPhiFluid.boundaryField();

                label patchesCopied = 0;
                label patchesSkipped = 0;

                forAll(alphaPhiBf, patchi)
                {
                    const word& patchName =
                        fluidMesh.boundary()[patchi].name();
                    const label neuPatchID =
                        mesh_.boundaryMesh().findPatchID(patchName);

                    if
                    (
                        neuPatchID != -1
                     && phiBf[neuPatchID].size() == alphaPhiBf[patchi].size()
                    )
                    {
                        phiBf[neuPatchID] == alphaPhiBf[patchi];
                        patchesCopied++;
                    }
                    else
                    {
                        patchesSkipped++;
                    }
                }

                if (!fluxPathLogged_)
                {
                    Info << "updatePrecursorFlux: copied conservative flux "
                         << "from '"
                         << fluidRegionName << "', " << alphaPhiIn.size()
                         << " internal faces, " << patchesCopied
                         << " boundary patches copied, " << patchesSkipped
                         << " boundary patches skipped (no name/size match)"
                         << endl;
                }

                gotConservativeFlux = true;
            }
        }
    }

    if (!gotConservativeFlux)
    {
        transport.correctFlux();

        if (!fluxPathLogged_)
        {
            Info << "updatePrecursorFlux: falling back to fvc::flux(U*alpha) ("
                 << fallbackReason << ") -- this message will not repeat."
                 << endl;
        }
    }
    fluxPathLogged_ = true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::neutronicsModels::liquidFuelPointKinetics::liquidFuelPointKinetics
(
    const fvMesh& mesh,
    const dictionary& nuclearData,
    const dictionary& neutronicsProperties,
    const volScalarField& oneGroupFlux,
    const volScalarField& defaultPrec,
    const label nDelayedGroups
)
:
    mesh_(mesh),
    fluidRegionName_
    (
        nuclearData.getOrDefault<word>("fluidRegionName", "fluidRegion")
    ),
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
    fluxPathLogged_(false),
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
    const wordList fuelZones
    (
        nuclearData.getOrDefault<wordList>("fuelZones", wordList())
    );
    if (fuelZones.size() == 0)
    {
        forAll(isFuel_, i)
        {
            isFuel_[i] = 1.0;
        }
    }
    else
    {
        forAll(fuelZones, i)
        {
            labelList zoneCells(mesh_.cellZones()[fuelZones[i]]);
            forAll(zoneCells, j)
            {
                isFuel_[zoneCells[j]] = 1.0;
            }
        }
    }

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

    pseudoTimeSteps_.setSize(nDelayedGroups);
    pseudoTimeStepSizes_.setSize(nDelayedGroups);
    pseudoTimeRelaxations_.setSize(nDelayedGroups);

    if (nuclearData.found("pseudoTimeStepsList"))
    {
        const labelList steps
        (
            nuclearData.getOrDefault<labelList>
            (
                "pseudoTimeStepsList",
                labelList(nDelayedGroups, defaultSteps)
            )
        );
        for (int i = 0; i < nDelayedGroups; i++)
        {
            pseudoTimeSteps_[i] =
                (i < steps.size() ? steps[i] : defaultSteps);
        }
    }
    else
    {
        for (int i = 0; i < nDelayedGroups; i++)
        {
            pseudoTimeSteps_[i] = defaultSteps;
        }
    }

    if (nuclearData.found("pseudoTimeStepSizeList"))
    {
        const scalarList sizes
        (
            nuclearData.getOrDefault<scalarList>
            (
                "pseudoTimeStepSizeList",
                scalarList(nDelayedGroups, defaultDt)
            )
        );
        for (int i = 0; i < nDelayedGroups; i++)
        {
            pseudoTimeStepSizes_[i] = (i < sizes.size() ? sizes[i] : defaultDt);
        }
    }
    else
    {
        for (int i = 0; i < nDelayedGroups; i++)
        {
            pseudoTimeStepSizes_[i] = defaultDt;
        }
    }

    if (nuclearData.found("pseudoTimeRelaxationList"))
    {
        const scalarList relaxations
        (
            nuclearData.getOrDefault<scalarList>
            (
                "pseudoTimeRelaxationList",
                scalarList(nDelayedGroups, defaultRelax)
            )
        );
        for (int i = 0; i < nDelayedGroups; i++)
        {
            pseudoTimeRelaxations_[i] =
                (i < relaxations.size() ? relaxations[i] : defaultRelax);
        }
    }
    else
    {
        for (int i = 0; i < nDelayedGroups; i++)
        {
            pseudoTimeRelaxations_[i] = defaultRelax;
        }
    }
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
    const volScalarField& diffCoeffPrec = transport.diffCoeffPrec();

    const label delayedGroups(prke.nDelayedGroups());
    const scalarList& lambdas(prke.lambdas());

    // Determine maximum number of iterations among precursors
    label maxPseudo(0);
    for (label i = 0; i < pseudoTimeSteps_.size(); ++i)
    {
        maxPseudo = max(maxPseudo, pseudoTimeSteps_[i]);
    }

    if (maxPseudo > 0)
    {
        scalarList finalPseudoResiduals(delayedGroups, -1.0);

        Info << "Pseudo time stepping initialization for precursors:"
             << nl
             << "  Max iterations: " << maxPseudo << nl
             << "  Per-group iterations: ";
        forAll(pseudoTimeSteps_, i)
        {
            Info << pseudoTimeSteps_[i] << " ";
        }
        Info << nl << "  Per-group dt: ";
        forAll(pseudoTimeStepSizes_, i)
        {
            Info << pseudoTimeStepSizes_[i] << " ";
        }
        Info << nl << "  Per-group relaxation: ";
        forAll(pseudoTimeRelaxations_, i)
        {
            Info << pseudoTimeRelaxations_[i] << " ";
        }
        Info << endl;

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
                        precursorSource(precI, prke),
                        phi,
                        "div(phi_,precStar_)",
                        fvc::div(phi),
                        fvc::interpolate(alpha)
                       *fvc::interpolate(diffCoeffPrec)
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
                Info << "  Pseudo time step " << (pseudoIter + 1)
                     << " / " << maxPseudo << endl;
            }
        }

        Info << "Initialization complete." << nl
             << "  Final residuals by precursor group:" << nl;
        forAll(finalPseudoResiduals, i)
        {
            if (finalPseudoResiduals[i] < 0.0)
            {
                Info << "    group " << i
                     << ": not solved (pseudoTimeSteps = 0)" << nl;
            }
            else
            {
                Info << "    group " << i << ": "
                     << finalPseudoResiduals[i] << nl;
            }
        }
        Info << endl;
    }
    else
    {
        // If pseudoTimeSteps = 0, do steady state
        Info << "Using standard steady-state solver for precursor "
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
                    precursorSource(precI, prke),
                    phi,
                    "div(phi_,precStar_)",
                    fvc::div(phi),
                    fvc::interpolate(alpha)
                   *fvc::interpolate(diffCoeffPrec)
                )
            );
            precEq.solve();
            precPKStar_[precI].storePrevIter();
        }
    }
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


void Foam::neutronicsModels::liquidFuelPointKinetics::solveTransient
(
    const liquidFuelTransport& transport,
    prkeIntegrator& prke,
    const scalar dt,
    const scalar rho,
    const scalar residual,
    const label maxIterations
)
{
    // Liquid-fuel fields of the precursor equations below
    const volScalarField& alpha = transport.alpha();
    const surfaceScalarField& phi = transport.phi();
    const volScalarField& diffCoeffPrec = transport.diffCoeffPrec();

    const scalarList& lambdas(prke.lambdas());

    // Iterate precursors and power till sufficiently small prec residual
    int neutroIter = 0;
    scalar neutroResidual = 0.0;

    do
    {
        Info << "Neutron iteration no:  " << neutroIter << nl << endl;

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
                    precursorSource(precI, prke),
                    phi,
                    "div(phi_,precStar_)",
                    fvc::ddt(alpha) + fvc::div(phi),
                    fvc::interpolate(alpha)*fvc::interpolate(diffCoeffPrec)
                )
            );

            scalar initRes = precEq.solve().max().initialResidual();
            neutroResidual = max(neutroResidual, initRes);

            // Convert to precs per total volume
            precPK_[precI] = precPKStar_[precI]*alpha;
            precPK_[precI].correctBoundaryConditions();

            // Calculate weighted precursors to be fed to power equation
            weightedPrecursors_[precI] = weightedPrecursor(precI);
        }

        // Calc power
        prke.advanceLiquidFuel(dt, rho, weightedPrecursors_);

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
}


// ************************************************************************* //
