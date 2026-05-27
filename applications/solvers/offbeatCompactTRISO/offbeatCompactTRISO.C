/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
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

Application
    offbeatCompactTRISO

Description
    Two-scale thermal + FP-diffusion solver for a cylindrical fuel compact
    containing TRISO particles.

    At each time step (and optionally within a coupling sub-iteration loop):
      1. Cs flux aggregation: the outward Cs flux at each TRISO outer surface
         is scaled by N_real and volume-averaged to build extSrc_N_Cs [mol/m³/s]
         registered on the compact mesh.
      2. Compact solve (thermal + FpDiffusion Cs): extendedThermoMechanics reads
         extSrc_N_Cs as an additive external source inside its FpDiffusion solver.
      3. N TRISO solves: compact T is gathered via one global reduce and applied
         to each TRISO's fixedValue outer BC; each proc then solves only its
         owned TRISOs (nCells()>0, parRun=false) for genuine parallel speedup.

    At user-specified failure times a number of real TRISO particles fail.
    The app randomly selects ceil(nRealFailed / N_real_per_group) intact TRISO
    groups, spawns a "failed_<name>" region for each (copying mesh, system and
    field state), and optionally uses a pre-placed solverDict with high D_SiC
    for the failed region.

    Case structure:
        constant/couplingDict          -- coupling parameters + failure events
        constant/<region>/polyMesh/    -- one mesh per region
        constant/<region>/solverDict   -- one solverDict per region
        system/<region>/fvSchemes
        system/<region>/fvSolution
        0/<region>/<fields>

    couplingDict format:
        macroRegion       compact_0;
        trisoRegions      ( triso_0 triso_1 ... );
        packingFraction   0.06;
        R_TRISO_outer     415e-6;        // [m]
        D_SiC_Cs          1e-16;         // [m²/s] — used for TRISO outer-patch flux
        nCouplingIter     1;
        // Note: D_graphite_Cs is configured in compact/solverDict FpDiffusionOptions
        failureTimes      ( 1e6 2e6 );   // [s]  optional
        failureCounts     ( 500 300 );   // [real TRISO]  optional
        randomSeed        42;

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "SortableList.H"
#include "globalFieldLists.H"
#include "dynamicFvMesh.H"
#include "offbeatTime.H"
#include "timeHandling.H"
#include "extendedThermoMechanics.H"
#include "OSspecific.H"

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

// * * * * * * * * * * * * * * * * * Local helpers  * * * * * * * * * * * * //

namespace
{

void spawnFailed
(
    const word& intactName,
    const word& failedName,
    dynamicFvMesh& intactMesh,
    const Time& runTime,
    autoPtr<dynamicFvMesh>& failedMeshPtr,
    autoPtr<Foam::solvers::extendedThermoMechanics>& failedSolverPtr
)
{
    Info << nl
         << "=========================================" << nl
         << " SPAWNING " << failedName
         << " from " << intactName
         << " at t=" << runTime.value() << nl
         << "=========================================" << nl;

    // Global case root (same on all procs) — for shared files.
    const fileName globalRoot = runTime.globalPath();
    // Per-processor root — equals globalRoot in serial, processorN/ in parallel.
    const fileName localRoot  = runTime.path();

    // 1. Force-write intact fields so per-processor time directories exist (collective).
    intactMesh.write();

    // 2. Shared file operations — master only (solverDict, fvSchemes, fvSolution).
    if (Pstream::master())
    {
        const fileName srcConst = globalRoot/runTime.constant()/intactName;
        const fileName dstConst = globalRoot/runTime.constant()/failedName;
        mkDir(dstConst);

        if (!isFile(dstConst/"solverDict"))
        {
            if (!Foam::cp(srcConst/"solverDict", dstConst/"solverDict"))
                FatalErrorInFunction
                    << "Failed to copy solverDict to " << dstConst
                    << exit(FatalError);
        }
        else
        {
            Info << "Using pre-placed solverDict for " << failedName << nl;
        }

        const fileName srcSys = globalRoot/"system"/intactName;
        const fileName dstSys = globalRoot/"system"/failedName;
        if (isDir(srcSys) && !isDir(dstSys))
        {
            mkDir(dstSys);
            if (isFile(srcSys/"fvSchemes"))
                Foam::cp(srcSys/"fvSchemes",  dstSys/"fvSchemes");
            if (isFile(srcSys/"fvSolution"))
                Foam::cp(srcSys/"fvSolution", dstSys/"fvSolution");
        }
    }

    // 3. Per-processor file operations — ALL processors.
    //    In serial localRoot == globalRoot; in parallel localRoot == processorN/.
    {
        // processorN/constant/intactName/polyMesh → processorN/constant/failedName/polyMesh
        const fileName srcPolyMesh = localRoot/runTime.constant()/intactName/"polyMesh";
        const fileName dstConstDir  = localRoot/runTime.constant()/failedName;
        mkDir(dstConstDir);
        if (!isDir(dstConstDir/"polyMesh"))
        {
            if (!Foam::cp(srcPolyMesh, dstConstDir/"polyMesh"))
                FatalErrorInFunction
                    << "Failed to copy polyMesh to " << dstConstDir
                    << exit(FatalError);
        }

        // processorN/timeName/intactName → processorN/timeName/failedName
        const fileName srcTime = localRoot/runTime.timeName()/intactName;
        const fileName dstTime = localRoot/runTime.timeName()/failedName;
        if (!isDir(srcTime))
            FatalErrorInFunction
                << "Source time directory not found: " << srcTime << nl
                << "Intact fields must be written at the failure time step."
                << exit(FatalError);
        if (!Foam::cp(srcTime, dstTime))
            FatalErrorInFunction
                << "Failed to copy time fields to " << dstTime
                << exit(FatalError);
    }

    // Barrier: all procs wait until all file operations are done.
    {
        label ok = 1;
        reduce(ok, minOp<label>());
    }

    // 5. Create failed mesh
    Info << "Creating mesh for " << failedName << "..." << nl;
    failedMeshPtr = dynamicFvMesh::New
    (
        IOobject
        (
            failedName,
            runTime.constant(),
            runTime,
            IOobject::MUST_READ
        )
    );

    // 6. Create failed solver
    Info << "Creating solver for " << failedName << "..." << nl;
    failedSolverPtr.reset
    (
        new Foam::solvers::extendedThermoMechanics(failedMeshPtr())
    );

    Info << " Spawned " << failedName << " successfully"
         << nl << "=========================================" << nl << nl;
}

} // namespace


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"

    Info << "Create time\n" << Foam::endl;

    offbeatTime runTime(Foam::Time::controlDictName, args);

    // ── couplingDict ──────────────────────────────────────────────────────────

    IOdictionary couplingDict
    (
        IOobject
        (
            "couplingDict",
            runTime.constant(),
            runTime,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const word compactName(couplingDict.lookup("macroRegion"));
    const wordList trisoNames(couplingDict.lookup("trisoRegions"));
    const label N = trisoNames.size();

    const scalar eta_TF  = couplingDict.lookupOrDefault<scalar>("packingFraction", 0.06);
    const scalar R_TRISO = couplingDict.get<scalar>("R_TRISO_outer");
    const scalar V_TRISO = (4.0/3.0) * M_PI * R_TRISO * R_TRISO * R_TRISO;

    // Per-group N_real: read from couplingDict (written by the Python case generator
    // using the full 360° ring volume so it is correct for wedge meshes).
    // Falls back to empty list; if empty, N_real is computed later from mesh cell volumes.
    const scalarList nRealFromDict
    (
        couplingDict.lookupOrDefault<scalarList>("nRealPerGroup", scalarList())
    );

    // Nominal 3-D positions (x=r, y=0, z) matching the transformPoints
    // translate vectors written by the Python case generator.  Using these
    // explicit positions for findCell() is more robust than relying on C()[0]
    // of a multi-block TRISO mesh whose cell-0 may be in any layer.
    const List<vector> trisoPositions
    (
        couplingDict.lookup("trisoPositions")
    );
    if (trisoPositions.size() != N)
        FatalErrorInFunction
            << "trisoPositions has " << trisoPositions.size()
            << " entries but trisoRegions has " << N
            << exit(FatalError);

    const label  nCoupling = couplingDict.lookupOrDefault<label>("nCouplingIter", 1);

    // Compact wedge fraction α_C/360 — used to convert between wedge-cell volumes
    // (compactMesh.V()) and the full 360° ring volumes (used in nRealPerGroup).
    // Must match the wedge_angle used in the compact blockMeshDict.
    const scalar compactWedgeDeg =
        couplingDict.lookupOrDefault<scalar>("compactWedgeAngleDeg", 0.5);
    const scalar compactWedgeFraction = compactWedgeDeg / 360.0;

    // Full-sphere TRISO outer surface area — used to scale the wedge flux to a
    // full-sphere flux before multiplying by N_real (full 360° ring count).
    const scalar A_T_sphere = 4.0 * M_PI * R_TRISO * R_TRISO;

    // Parameters for FGR production tracking from TRISO Q field
    const scalar yieldCs   = couplingDict.lookupOrDefault<scalar>("yieldCs",   0.145);
    const scalar E_fission = couplingDict.lookupOrDefault<scalar>("E_fission", 3.2e-11);
    const scalar N_Av      = 6.022e23;

    const scalarList failureTimes
    (
        couplingDict.lookupOrDefault<scalarList>("failureTimes", scalarList())
    );
    const labelList failureCounts
    (
        couplingDict.lookupOrDefault<labelList>("failureCounts", labelList())
    );
    const label randomSeed = couplingDict.lookupOrDefault<label>("randomSeed", 42);

    if (failureTimes.size() != failureCounts.size())
        FatalErrorInFunction
            << "failureTimes and failureCounts must have the same length"
            << exit(FatalError);

    List<bool> failureFired(failureTimes.size(), false);

    Info << "Compact region: " << compactName << nl;
    Info << "TRISO groups:   " << N << nl;
    if (failureTimes.size())
        Info << "Failure events: " << failureCounts
             << " particles at t = " << failureTimes << " s" << nl;
    Info << endl;

    // ── compact mesh ──────────────────────────────────────────────────────────

    autoPtr<dynamicFvMesh> compactMeshPtr = dynamicFvMesh::New
    (
        IOobject
        (
            compactName,
            runTime.constant(),
            runTime,
            IOobject::MUST_READ
        )
    );
    dynamicFvMesh& compactMesh = compactMeshPtr();

    // ── compact Cs external-source field ─────────────────────────────────────
    // The compact Cs PDE (∂N_Cs/∂t - ∇·(D ∇N_Cs) = extSrc_N_Cs) is solved
    // by extendedThermoMechanics via its FpDiffusion transport solver.
    // This app computes the TRISO Cs release rate and writes it into
    // "extSrc_N_Cs", which fissionProductsDiffusionSolver picks up as an
    // additive source at each call to its updateCoefficients().

    const dimensionSet dimMolPerVolPerTime(0, -3, -1, 0, 1, 0, 0); // mol/m³/s

    volScalarField extSrc_N_Cs
    (
        IOobject
        (
            "extSrc_N_Cs",
            runTime.timeName(),
            compactMesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        compactMesh,
        dimensionedScalar("zero", dimMolPerVolPerTime, 0.0)
    );

    // ── compact solver ────────────────────────────────────────────────────────

    Foam::solvers::extendedThermoMechanics compactSolver(compactMesh);

    // Register global FGR field on compact mesh so the fpRelease function
    // object picks it up alongside the per-compact fpRelease_Cs.
    {
        uniformDimensionedScalarField* ptr = new uniformDimensionedScalarField
        (
            IOobject
            (
                "fpRelease_TotalCs",
                runTime.constant(),
                compactMesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            dimensionedScalar(dimless, scalar(0))
        );
        ptr->store(ptr);
    }

    // Persistent FGR accumulators — written to the time directory so they
    // survive restarts (both counters reset to 0 on restart otherwise,
    // making TotalCs incorrect when failure fires after a mid-run restart).
    static const dimensionSet dimMol(0, 0, 0, 0, 1, 0, 0);

    uniformDimensionedScalarField totalProdCsField
    (
        IOobject
        (
            "totalProdCsGlobal",
            runTime.timeName(),
            compactMesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        dimensionedScalar("zero", dimMol, scalar(0))
    );

    uniformDimensionedScalarField cumulReleasedCsField
    (
        IOobject
        (
            "cumulReleasedCsGlobal",
            runTime.timeName(),
            compactMesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        dimensionedScalar("zero", dimMol, scalar(0))
    );

    scalar& totalProdCsGlobal  = totalProdCsField.value();
    scalar& cumulReleasedCs    = cumulReleasedCsField.value();
    // Tracks releasedN_Cs from the previous time step within this run segment
    // to compute increments; re-initialised to 0 on each restart (correct,
    // because releasedN_Cs itself resets to 0 in the FpDiffusion solver).
    scalar prevReleasedN_Cs = 0.0;

    // ── TRISO meshes + solvers ────────────────────────────────────────────────

    PtrList<dynamicFvMesh> trisoMeshList(N);
    PtrList<Foam::solvers::extendedThermoMechanics> trisoSolverList(N);

    labelList compactCellIdx(N, -1);  // compact cell index for TRISO k
    scalarList nRealIntact(N, 0.0);   // number of intact real TRISO represented by group k
    List<bool> trisoFailed(N, false); // true once group k has been spawned as failed

    for (label k = 0; k < N; k++)
    {
        trisoMeshList.set
        (
            k,
            dynamicFvMesh::New
            (
                IOobject
                (
                    trisoNames[k],
                    runTime.constant(),
                    runTime,
                    IOobject::MUST_READ
                )
            ).release()
        );

        // Locate the compact cell that this TRISO sits in.
        // Use the nominal position from couplingDict.trisoPositions (= the
        // exact translate vector passed to transformPoints), which is guaranteed
        // to lie at the compact cell centre.  Relying on C()[0] of a
        // multi-block TRISO mesh is fragile because block-mesh cell numbering
        // may place cell-0 in any layer.
        compactCellIdx[k] = compactMesh.findCell(trisoPositions[k]);

        // In parallel findCell only searches local cells; -1 on non-owning procs is expected
        {
            label found = (compactCellIdx[k] >= 0) ? 1 : 0;
            reduce(found, maxOp<label>());
            if (!found)
                FatalErrorInFunction
                    << "TRISO " << trisoNames[k]
                    << " position " << trisoPositions[k]
                    << " not found inside compact mesh on any processor." << nl
                    << "Check trisoPositions in couplingDict and that the compact"
                    << " mesh spans the correct radial/axial range."
                    << exit(FatalError);
        }

        {
            scalar nReal_k =
                (k < nRealFromDict.size())
                ? nRealFromDict[k]
                : (compactCellIdx[k] >= 0
                    ? eta_TF * compactMesh.V()[compactCellIdx[k]] / V_TRISO
                    : scalar(0));
            reduce(nReal_k, maxOp<scalar>());
            nRealIntact[k] = nReal_k;
        }

        trisoSolverList.set
        (
            k,
            new Foam::solvers::extendedThermoMechanics(trisoMeshList[k])
        );

        Info << "  " << trisoNames[k]
             << "  compact cell " << compactCellIdx[k]
             << "  N_real = " << nRealIntact[k] << nl;
    }

    Info << endl;

    // ── adjustable time ───────────────────────────────────────────────────────

    timeHandling adjustableTime(compactMesh, runTime);

    // End time: minimum across all solvers
    {
        scalar endT = compactSolver.endTime();
        for (label k = 0; k < N; k++)
            endT = min(endT, trisoSolverList[k].endTime());
        runTime.setEndTime(endT);
        adjustableTime.setLastTimeMarker(endT);
    }

    // ── failed TRISO — grown dynamically at runtime ───────────────────────────

    std::vector<autoPtr<dynamicFvMesh>> failedMeshList;
    std::vector<autoPtr<Foam::solvers::extendedThermoMechanics>> failedSolverList;
    std::vector<label>  failedCellIdx;  // compact cell each failed solver belongs to
    std::vector<scalar> failedNReal;    // N_real carried by each failed solver
    std::vector<bool>   failedHasRun;   // true after first correctPhysics (guards extSrc spike)

    // ── random number generator ───────────────────────────────────────────────

    std::mt19937 rng(static_cast<unsigned int>(randomSeed));

    // ── time loop ─────────────────────────────────────────────────────────────

    while (runTime.run())
    {
        runTime++;

        Info << "Time = " << runTime.userTime() << runTime.unit()
             << nl << endl;

        // ── failure events ────────────────────────────────────────────────────

        forAll(failureTimes, ei)
        {
            if
            (
                !failureFired[ei]
             && runTime.value() >= failureTimes[ei]
             && (runTime.value() - runTime.deltaT().value()) < failureTimes[ei]
            )
            {
                // Compute average N_real of intact groups for sizing the spawn count
                scalar sumIntact = 0.0;
                label  cntIntact = 0;
                for (label k = 0; k < N; k++)
                    if (!trisoFailed[k]) { sumIntact += nRealIntact[k]; cntIntact++; }
                const scalar avgNRealPerGroup =
                    (cntIntact > 0) ? sumIntact / cntIntact : 1.0;
                const label nGroups =
                    label(std::ceil(failureCounts[ei] / avgNRealPerGroup));

                // Collect still-intact group indices
                std::vector<label> candidates;
                for (label k = 0; k < N; k++)
                {
                    if (!trisoFailed[k])
                        candidates.push_back(k);
                }

                std::shuffle(candidates.begin(), candidates.end(), rng);

                scalar remainingFailures = failureCounts[ei];

                Info << "Failure event " << ei
                    << ": distributing " << remainingFailures
                    << " failed particles over representative groups" << nl;

                for (label j = 0; j < label(candidates.size()); j++)
                {
                    if (remainingFailures <= SMALL)
                        break;

                    const label k = candidates[j];

                    const scalar available = nRealIntact[k];

                    if (available <= SMALL)
                        continue;

                    // how many particles fail in this group
                    const scalar failHere =
                        min(remainingFailures, available);

                    // --- create failed solver if first time this group is hit
                    if (!trisoFailed[k])
                    {
                        const word intactName = trisoNames[k];
                        const word failedName = "failed_" + intactName;

                        failedMeshList.emplace_back();
                        failedSolverList.emplace_back();

                        spawnFailed
                        (
                            intactName,
                            failedName,
                            trisoMeshList[k],
                            runTime,
                            failedMeshList.back(),
                            failedSolverList.back()
                        );

                        failedCellIdx.push_back(compactCellIdx[k]);
                        failedNReal.push_back(0.0);    // will accumulate below
                        failedHasRun.push_back(false); // extSrc skipped until after first correctPhysics

                        trisoFailed[k] = true;
                    }

                    // index of this failed group
                    const label fi = failedNReal.size() - 1;

                    // --- update weights
                    nRealIntact[k] -= failHere;
                    failedNReal[fi] += failHere;

                    remainingFailures -= failHere;
                }

                failureFired[ei] = true;
            }
        }



        // ── coupling loop ─────────────────────────────────────────────────────
        // Order: aggregate TRISO Cs fluxes → compact solve (thermal + Cs) → TRISO solve.
        // extSrc_N_Cs carries the TRISO Cs release rate [mol/m³/s] into the compact
        // FpDiffusion solver (picked up via fissionProductsDiffusionSolver::updateCoefficients).
        // On the first iteration of the first time step extSrc_N_Cs is zero; subsequent
        // iterations (nCouplingIter > 1) and time steps use the updated TRISO state.

        for (label iter = 0; iter < nCoupling; iter++)
        {
            // 1. Aggregate Cs flux from current TRISO state → extSrc_N_Cs [mol/m³/s]
            //
            // Each proc computes local (sum, not gSum) fluxes for the TRISOs it owns
            // (nCells() > 0 after manual decomposition).  Two global reduces replace the
            // previous N individual gSum calls, then all procs update their slice of the
            // compact mesh extSrc_N_Cs field.
            extSrc_N_Cs = dimensionedScalar("zero", dimMolPerVolPerTime, 0.0);

            // --- intact TRISOs ---
            scalarList Q_wedge_k(N, scalar(0));
            scalarList A_wedge_k(N, scalar(0));
            for (label k = 0; k < N; k++)
            {
                if (nRealIntact[k] < SMALL) continue;
                const fvMesh& tMesh = trisoMeshList[k];
                if (tMesh.nCells() == 0) continue;  // owned by another proc
                if (!tMesh.foundObject<volScalarField>("N_Cs")) continue;

                const volScalarField& N_Cs_triso =
                    tMesh.lookupObject<volScalarField>("N_Cs");
                const label pId = tMesh.boundaryMesh().findPatchID("outer");
                if (pId < 0) continue;

                const scalarField snGrad =
                    N_Cs_triso.boundaryField()[pId].snGrad();
                const scalarField& magSf_T =
                    tMesh.magSf().boundaryField()[pId];

                scalarField diffAtOuter(magSf_T.size(), scalar(0));
                if (tMesh.foundObject<volScalarField>("diffN_Cs"))
                    diffAtOuter =
                        tMesh.lookupObject<volScalarField>("diffN_Cs")
                            .boundaryField()[pId].patchInternalField();

                Q_wedge_k[k] = sum(-diffAtOuter * snGrad * magSf_T);
                A_wedge_k[k] = sum(magSf_T);
            }
            reduce(Q_wedge_k, sumOp<scalarList>());
            reduce(A_wedge_k, sumOp<scalarList>());

            for (label k = 0; k < N; k++)
            {
                if (nRealIntact[k] < SMALL || A_wedge_k[k] < SMALL) continue;
                const scalar Q_sphere = Q_wedge_k[k] * (A_T_sphere / A_wedge_k[k]);
                const label cCell = compactCellIdx[k];
                if (cCell >= 0)
                    extSrc_N_Cs[cCell] +=
                        nRealIntact[k] * Q_sphere
                        / (compactMesh.V()[cCell] / compactWedgeFraction);
            }

            // --- failed TRISOs ---
            // failedHasRun[fi] is false on the spawning step to avoid a nonphysical
            // extSrc spike (N_Cs still intact but diffN_Cs already reflects failed D).
            const label nFailed = label(failedSolverList.size());
            scalarList Q_wedge_f(nFailed, scalar(0));
            scalarList A_wedge_f(nFailed, scalar(0));
            for (label fi = 0; fi < nFailed; fi++)
            {
                if (!failedHasRun[fi]) continue;
                const fvMesh& tMesh = failedMeshList[fi]();
                if (tMesh.nCells() == 0) continue;  // owned by another proc
                if (!tMesh.foundObject<volScalarField>("N_Cs")) continue;

                const volScalarField& N_Cs_triso =
                    tMesh.lookupObject<volScalarField>("N_Cs");
                const label pId = tMesh.boundaryMesh().findPatchID("outer");
                if (pId < 0) continue;

                const scalarField snGrad =
                    N_Cs_triso.boundaryField()[pId].snGrad();
                const scalarField& magSf_T =
                    tMesh.magSf().boundaryField()[pId];

                scalarField diffAtOuterF(magSf_T.size(), scalar(0));
                if (tMesh.foundObject<volScalarField>("diffN_Cs"))
                    diffAtOuterF =
                        tMesh.lookupObject<volScalarField>("diffN_Cs")
                            .boundaryField()[pId].patchInternalField();

                Q_wedge_f[fi] = sum(-diffAtOuterF * snGrad * magSf_T);
                A_wedge_f[fi] = sum(magSf_T);
            }
            if (nFailed > 0)
            {
                reduce(Q_wedge_f, sumOp<scalarList>());
                reduce(A_wedge_f, sumOp<scalarList>());
            }

            for (label fi = 0; fi < nFailed; fi++)
            {
                if (!failedHasRun[fi] || A_wedge_f[fi] < SMALL) continue;
                const scalar Q_sphereF = Q_wedge_f[fi] * (A_T_sphere / A_wedge_f[fi]);
                const label cCell = failedCellIdx[fi];
                if (cCell >= 0)
                    extSrc_N_Cs[cCell] +=
                        failedNReal[fi] * Q_sphereF
                        / (compactMesh.V()[cCell] / compactWedgeFraction);
            }

            // 2. Compact solve: thermal + FpDiffusion Cs (reads extSrc_N_Cs)
            compactSolver.correctPhysics();

            // 3. Push compact T to each TRISO/failed fixedValue outer BC.
            //    All MPI is done here while parRun=true; none inside the solve loop.
            //    Each proc reads only its local compact cells (cCell >= 0), then a
            //    single vectorised reduce collects all values across procs.
            {
                const volScalarField& T_compact =
                    compactMesh.lookupObject<volScalarField>("T");

                scalarList T_outer_k(N, scalar(0));
                for (label k = 0; k < N; k++)
                {
                    const label cCell = compactCellIdx[k];
                    if (cCell >= 0)
                        T_outer_k[k] = T_compact[cCell];
                }
                reduce(T_outer_k, sumOp<scalarList>());

                scalarList T_outer_f(nFailed, scalar(0));
                for (label fi = 0; fi < nFailed; fi++)
                {
                    const label cCell = failedCellIdx[fi];
                    if (cCell >= 0)
                        T_outer_f[fi] = T_compact[cCell];
                }
                if (nFailed > 0)
                    reduce(T_outer_f, sumOp<scalarList>());

                auto applyOuterT = [](fvMesh& tMesh, const scalar Tval)
                {
                    const label pId = tMesh.boundaryMesh().findPatchID("outer");
                    if (pId < 0) return;
                    volScalarField& Tf =
                        tMesh.lookupObjectRef<volScalarField>("T");
                    Tf.boundaryFieldRef()[pId] == Tval;
                };

                for (label k = 0; k < N; k++)
                    applyOuterT(trisoMeshList[k], T_outer_k[k]);
                for (label fi = 0; fi < nFailed; fi++)
                    applyOuterT(failedMeshList[fi](), T_outer_f[fi]);
            }

            // 4. Parallel TRISO solves: each proc solves only its owned TRISOs
            //    (nCells()>0 after manual decomp).  parRun=false: linear-solver
            //    gSum becomes local-only — safe because each TRISO mesh has no
            //    inter-processor patches; fixedValue BC has no MPI.
            {
                const bool savedParRun = Pstream::parRun();
                Pstream::parRun() = false;

                for (label k = 0; k < N; k++)
                    if (trisoMeshList[k].nCells() > 0)
                        trisoSolverList[k].correctPhysics();

                for (label fi = 0; fi < nFailed; fi++)
                    if (failedMeshList[fi]().nCells() > 0)
                        failedSolverList[fi]->correctPhysics();

                Pstream::parRun() = savedParRun;
            }
            // failedHasRun must be set on ALL procs — it gates the flux loop above.
            for (label fi = 0; fi < nFailed; fi++)
                failedHasRun[fi] = true;
        }

        // ── global FGR update ─────────────────────────────────────────────────
        // totalProdCsGlobal: Cs produced in the compact-wedge fraction of all
        //   real TRISO kernels [mol], derived from each TRISO's actual Q field.
        //   This automatically goes to zero when VHGR drops to 0 (e.g. shutdown).
        //   Scaling: compactWedgeFraction × nReal × yieldCs × P_kernel_wedge
        //            × (A_T_sphere / A_T_wedge) / E_fission / N_Av × dt
        //   which equals compactWedgeFraction × nReal × CsProdRate_per_sphere × dt —
        //   consistent with the compact-boundary release units.
        //
        // cumulReleasedCs: Cs released at compact outer patches [mol, compact wedge].
        //   Built from increments of releasedN_Cs (which resets on restart).
        //   The extSrc spike at the failure step is suppressed by the failedHasRun
        //   guard in the extSrc loop, so the compact N_Cs and its releasedN_Cs
        //   reflect only the physical kernel-driven release.
        {
            // Production from TRISO Q field (intact groups — no production in failed
            // TRISOs whose VHGR is zero from the moment of spawning).
            // Local sums on owning procs, then two global reduces (same pattern as flux).
            {
                scalarList P_wedge_k(N, scalar(0));
                scalarList A_FGR_k(N, scalar(0));
                for (label k = 0; k < N; k++)
                {
                    if (nRealIntact[k] < SMALL) continue;
                    const fvMesh& tMesh = trisoMeshList[k];
                    if (tMesh.nCells() == 0) continue;
                    if (!tMesh.foundObject<volScalarField>("Q")) continue;

                    const volScalarField& Q_triso =
                        tMesh.lookupObject<volScalarField>("Q");
                    const label pId = tMesh.boundaryMesh().findPatchID("outer");
                    P_wedge_k[k] = sum(Q_triso.primitiveField() * tMesh.V().field());
                    A_FGR_k[k]   = sum(tMesh.magSf().boundaryField()[pId]);
                }
                reduce(P_wedge_k, sumOp<scalarList>());
                reduce(A_FGR_k,   sumOp<scalarList>());

                for (label k = 0; k < N; k++)
                {
                    if (nRealIntact[k] < SMALL || A_FGR_k[k] < SMALL) continue;
                    totalProdCsGlobal +=
                        compactWedgeFraction * nRealIntact[k]
                        * yieldCs * P_wedge_k[k] * (A_T_sphere / A_FGR_k[k])
                        / E_fission / N_Av * runTime.deltaT().value();
                }
            }

            // Release from compact outer boundary (spike-free thanks to failedHasRun)
            scalar curReleasedN_Cs = 0.0;
            if (compactMesh.foundObject<uniformDimensionedScalarField>("releasedN_Cs"))
            {
                curReleasedN_Cs =
                    compactMesh.lookupObject<uniformDimensionedScalarField>
                    ("releasedN_Cs").value();
            }
            const scalar deltaReleased =
                max(curReleasedN_Cs - prevReleasedN_Cs, scalar(0));
            cumulReleasedCs  += deltaReleased;
            prevReleasedN_Cs  = curReleasedN_Cs;

            const scalar fpTotal =
                totalProdCsGlobal > SMALL
                ? cumulReleasedCs / totalProdCsGlobal
                : scalar(0);

            compactMesh.lookupObjectRef<uniformDimensionedScalarField>
                ("fpRelease_TotalCs").value() = fpTotal;

            Info << "Global Cs FGR = " << fpTotal
                 << "  (released " << cumulReleasedCs
                 << " mol / produced " << totalProdCsGlobal << " mol)" << nl;
        }

        // ── write ─────────────────────────────────────────────────────────────

        if (adjustableTime.write())
            runTime.write();

        // ── adaptive deltaT ───────────────────────────────────────────────────

        if (runTime.value() < runTime.endTime().value())
        {
            scalar deltaT = GREAT;
            deltaT = min(deltaT, compactSolver.maxDeltaT());
            // All procs call maxDeltaT() for all TRISOs (no nCells guard).
            // The internal nextDeltaT() functions use MPI collectives (gMax, gMin,
            // gSum) that must be called by all procs collectively.  Non-owning procs
            // have empty meshes and contribute nothing to the global sum/max/min but
            // must participate in the collective to avoid a deadlock.
            for (label k = 0; k < N; k++)
                deltaT = min(deltaT, trisoSolverList[k].maxDeltaT());
            for (label fi = 0; fi < label(failedSolverList.size()); fi++)
                deltaT = min(deltaT, failedSolverList[fi]->maxDeltaT());
            // Reduce as a safety net for any floating-point divergence across procs.
            reduce(deltaT, minOp<scalar>());

            // Constrain deltaT to land exactly on each unfired failure time.
            // A failure event is a discontinuity in TRISO boundary conditions;
            // stepping over it shifts the event by up to one deltaT, which
            // biases the cumulative FGR history.  Same approach as
            // constantHeatSource uses for power-history time markers.
            forAll(failureTimes, ei)
            {
                if (failureFired[ei]) continue;
                const scalar dtToFailure = failureTimes[ei] - runTime.value();
                if (dtToFailure <= SMALL) continue;
                if (deltaT > dtToFailure)
                    deltaT = dtToFailure;
                else if (dtToFailure / deltaT < 5.0)
                    deltaT = dtToFailure / std::ceil(dtToFailure / deltaT);
            }

            adjustableTime.setDeltaT(deltaT);
        }

        Info << "Execution Time = " << runTime.elapsedCpuTime() << " s"
             << "  Clock Time = " << runTime.elapsedClockTime() << " s"
             << nl << endl;
    }

    runTime.writeNow();
    clearGlobalFields();
    Info << "\n end \n";

    return 0;
}


// ************************************************************************* //
