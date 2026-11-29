/*---------------------------------------------------------------------------*\
|       ______          _   __           ______                               |
|      / ____/  ___    / | / /          / ____/  ____   ____ _   ____ ___     |
|     / / __   / _ \  /  |/ /  ______  / /_     / __ \ / __ `/  / __ `__ \    |
|    / /_/ /  /  __/ / /|  /  /_____/ / __/    / /_/ // /_/ /  / / / / / /    |
|    \____/   \___/ /_/ |_/          /_/       \____/ \__,_/  /_/ /_/ /_/     |
|    Copyright (C) 2015 - 2022 EPFL                                           |
|                                                                             |
|    Built on OpenFOAM v2512                                                  |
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

#include "pointKineticNeutronics.H"
#include "zeroGradientFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"
#include "emptyPolyPatch.H"
#include "processorPolyPatch.H"
#include "fvc.H"
#include "fvm.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

//- Read a list entry of reactorState, or return the default if absent.
//  The entries of reactorState are text tokens, also when the case is
//  written in binary format (the file header then says binary). A list with
//  a size prefix, as written by dictionary::set, would then be read as raw
//  binary data, which a token stream cannot provide (ITstream::readRaw is
//  not implemented): the list is therefore always parsed as ASCII.
template<class ListType>
ListType readReactorStateList
(
    const Foam::dictionary& dict,
    const Foam::word& keyword,
    const ListType& deflt
)
{
    const Foam::entry* eptr =
        dict.findEntry(keyword, Foam::keyType::LITERAL);

    if (!eptr)
    {
        return deflt;
    }

    Foam::ITstream& is = eptr->stream();
    is.format(Foam::IOstreamOption::ASCII);

    ListType value(is);
    dict.checkITstream(is, keyword);

    return value;
}

} // End anonymous namespace


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(pointKineticNeutronics, 0);

    addToRunTimeSelectionTable
    (
        solver,
        pointKineticNeutronics,
        dynamicFvMesh
    );
}
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::solvers::pointKineticNeutronics::feedbackFieldValues
Foam::solvers::pointKineticNeutronics::computeFeedbackFieldValues() const
{
    // Create field for weighting. This is currently done on the
    // oneGroupFlux, rather than on the energy-dependent adjoint. It will be
    // changed in the future
    volScalarField oneGroupFluxSqr(sqr(oneGroupFlux_));

    scalar domainIntegratedFluxSqrFuel
    (
        fvc::domainIntegrate(oneGroupFluxSqr*fuelFeedbackCellField_).value()
    );
    scalar domainIntegratedFluxSqrCool
    (
        fvc::domainIntegrate(oneGroupFluxSqr*coolFeedbackCellField_).value()
    );

    // Compute average perturbed values
    feedbackFieldValues values;

    values.TFuelValue =
        fvc::domainIntegrate
        (
            oneGroupFluxSqr*TFuel_*fuelFeedbackCellField_
        ).value()/
        domainIntegratedFluxSqrFuel;

    values.TCladValue =
        fvc::domainIntegrate
        (
            oneGroupFluxSqr*TClad_*fuelFeedbackCellField_
        ).value()/
        domainIntegratedFluxSqrFuel;

    values.TCoolValue =
        fvc::domainIntegrate
        (
            oneGroupFluxSqr*TCool_*coolFeedbackCellField_
        ).value()/
        domainIntegratedFluxSqrCool;

    values.rhoCoolValue =
        fvc::domainIntegrate
        (
            oneGroupFluxSqr*rhoCool_*coolFeedbackCellField_
        ).value()/
        domainIntegratedFluxSqrCool;

    values.TStructValue =
        fvc::domainIntegrate
        (
            oneGroupFluxSqr*TStruct_*structFeedbackCellField_
        ).value()/
        fvc::domainIntegrate(oneGroupFluxSqr*structFeedbackCellField_).value();

    values.TStructMechValue =
        fvc::domainIntegrate
        (
            oneGroupFluxSqr*TStructMech_*structMechFeedbackCellField_
        ).value()/
        fvc::domainIntegrate
        (
            oneGroupFluxSqr*structMechFeedbackCellField_
        ).value();

    values.TDrivelineValue =
        fvc::domainIntegrate
        (
            oneGroupFluxSqr*TStruct_*drivelineFeedbackCellField_
        ).value()/
        fvc::domainIntegrate
        (
            oneGroupFluxSqr*drivelineFeedbackCellField_
        ).value();

    return values;
}


Foam::solvers::pointKineticNeutronics::reactivityTerms
Foam::solvers::pointKineticNeutronics::correctReactivity
(
    const feedbackFieldValues& values
)
{
    reactivityTerms terms;

    // Temperature and density feedbacks

    terms.DopplerReactivity = 0.0;
    if (fastNeutrons_)
    {
        terms.DopplerReactivity = -coeffDoppler_*
            Foam::log
            (
                max(values.TFuelValue, SMALL)/max(TFuelRef_, SMALL)
            );
    }
    else // For thermal spectrum
    {
        terms.DopplerReactivity =
            coeffDoppler_*(sqrt(values.TFuelValue) - sqrt(TFuelRef_));
    }

    terms.TFuelReactivity =
        coeffTFuel_*(values.TFuelValue - TFuelRef_);

    terms.TCladReactivity =
        coeffTClad_*(values.TCladValue - TCladRef_);

    terms.TCoolReactivity =
        coeffTCool_*(values.TCoolValue - TCoolRef_);

    terms.rhoCoolReactivity =
        coeffRhoCool_*(values.rhoCoolValue - rhoCoolRef_);

    terms.TStructReactivity =
        coeffTStruct_*(values.TStructValue - TStructRef_);

    terms.TStructMechReactivity =
        coeffTStructMech_*(values.TStructMechValue - TStructMechRef_);

    // Driveline reactivity
    terms.drivelineExpValue =
        coeffDrivelineExp_*(values.TDrivelineValue - TDrivelineRef_);
    terms.drivelineReactivity =
        calcDrivelineReactivity(terms.drivelineExpValue);

    // GEM reactivity
    const Pair<scalar> GEMLevelAndReactivity(calcGEMLevelAndReactivity());
    terms.GEMSodiumLevel = GEMLevelAndReactivity.first();
    terms.GEMReactivity = GEMLevelAndReactivity.second();

    // External reactivity
    const scalar t(mesh_.time().timeOutputValue());
    terms.externalReactivity = externalReactivityTimeProfile_.value(t);

    // Boron reactivity
    terms.boronReactivity = boronReactivityTimeProfile_.value(t);

    // Update total reactivity
    totalReactivity_ =
            precEquilibriumReactivity_
        +   terms.externalReactivity
        +   terms.DopplerReactivity
        +   terms.TFuelReactivity
        +   terms.TCladReactivity
        +   terms.TCoolReactivity
        +   terms.rhoCoolReactivity
        +   terms.TStructReactivity
        +   terms.TStructMechReactivity
        +   terms.drivelineReactivity
        +   terms.GEMReactivity
        +   terms.boronReactivity;

    return terms;
}


void Foam::solvers::pointKineticNeutronics::updatePrecursorFlux()
{
    // fvc::flux(U*alpha) is not divergence-free, since U is reconstructed
    // from the fluid face flux. If the fluid mesh matches the first cells
    // and internal faces of this mesh index for index, copy the fluid
    // alphaPhi directly. Otherwise fall back to fvc::flux(U*alpha).
    //
    // The chosen path is logged once per run.
    static bool updatePrecursorFluxLogged = false;

    bool gotConservativeFlux = false;
    word fallbackReason = "not attempted";

    const word fluidRegionName
    (
        nuclearData_.getOrDefault<word>("fluidRegionName", "fluidRegion")
    );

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

            if (!updatePrecursorFluxLogged)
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

                surfaceScalarField& phiNeu = liquidFuelFields().phiRef();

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

                if (!updatePrecursorFluxLogged)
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
        liquidFuelFields().correctFlux();

        if (!updatePrecursorFluxLogged)
        {
            Info << "updatePrecursorFlux: falling back to fvc::flux(U*alpha) ("
                 << fallbackReason << ") -- this message will not repeat."
                 << endl;
        }
    }
    updatePrecursorFluxLogged = true;
}


void Foam::solvers::pointKineticNeutronics::solveSolidFuel()
{
    // True in the first time step of the run, whose first solve
    // establishes the feedback references
    bool initialize = false;
    if (mesh_.time().timeIndex() == mesh_.time().startTimeIndex()+1)
    {
        initialize = true;
    }

    const feedbackFieldValues values(computeFeedbackFieldValues());

    // The references are established at the first solve of the run only:
    // the next Picard sweeps of the first time step would otherwise read
    // them back from reactorState, rounded to writePrecision by
    // dictionary::set
    if (initialize && !feedbackRefsSet_)
    {
        feedbackRefsSet_ = true;

        // TFuelRef limited as it appears in a fraction denominator if doing
        // fastNeutrons (for the Doppler coeff)

        TFuelRef_ =
            reactorState_.getOrDefault<scalar>("TFuelRef", values.TFuelValue);

        TCladRef_ =
            reactorState_.getOrDefault<scalar>("TCladRef", values.TCladValue);

        TCoolRef_ =
            reactorState_.getOrDefault<scalar>("TCoolRef", values.TCoolValue);

        rhoCoolRef_ =
            reactorState_.getOrDefault<scalar>
            (
                "rhoCoolRef",
                values.rhoCoolValue
            );

        TStructRef_ =
            reactorState_.getOrDefault<scalar>
            (
                "TStructRef",
                values.TStructValue
            );

        TStructMechRef_ =
            reactorState_.getOrDefault<scalar>
            (
                "TStructMechRef",
                values.TStructMechValue
            );

        TDrivelineRef_ =
            reactorState_.getOrDefault<scalar>
            (
                "TDrivelineRef",
                values.TDrivelineValue
            );

        // Since a T*Ref_ are scalars, the value inside the dictionary is not
        // updated at runTime automatically. The line below resets the SCALAR
        // IN THE DICTIONARY at runTime so that the dictionary is written with
        // the updated value.
        reactorState_.set("TFuelRef", TFuelRef_);
        reactorState_.set("TCladRef", TCladRef_);
        reactorState_.set("TCoolRef", TCoolRef_);
        reactorState_.set("rhoCoolRef", rhoCoolRef_);
        reactorState_.set("TStructRef", TStructRef_);
        reactorState_.set("TStructMechRef", TStructMechRef_);
        reactorState_.set("TDrivelineRef", TDrivelineRef_);
    }

    const reactivityTerms terms(correctReactivity(values));

    // Get current simulation time
    const scalar timeOutput(mesh_.time().timeOutputValue());

    // Update external source power
    if (externalSourceNeutronics_)
    {
        if (externalSourceMode_ == "transient")
        {
            if (externalSourceModulationTimeProfile_.valid())
            {
                externalSourceModulation_ =
                    externalSourceModulationTimeProfile_.value(timeOutput);
            }
        }
        else if (externalSourceMode_ == "powerMonitoring")
        {
            // The power record and the source modulation are updated once
            // per time step, at its first solve, from the power at the end
            // of the previous step. The other Picard sweeps of the step keep
            // them (the modulation used to be multiplied at every sweep)
            if (timeIndex_ != mesh_.time().timeIndex())
            {
                powerRecordPtr_.append
                (
                    Foam::Tuple2<scalar, scalar>(timeOutput, power_)
                );

                scalar powerDelayed
                (
                    Foam::interpolationTable<scalar>::interpolateValue
                    (
                        powerRecordPtr_,
                        timeOutput - powerModulationDelay_
                    )
                );

                // Drop the entries that no later look-up can reach (look-up
                // times only grow): the look-ups are unchanged, and the
                // record, which is part of the restart state, stays bounded
                label firstNeeded = 0;
                forAll(powerRecordPtr_, i)
                {
                    if
                    (
                        powerRecordPtr_[i].first()
                     <= timeOutput - powerModulationDelay_
                    )
                    {
                        firstNeeded = i;
                    }
                }
                if (firstNeeded > 0)
                {
                    powerRecordPtr_ = List<Tuple2<scalar, scalar>>
                    (
                        SubList<Tuple2<scalar, scalar>>
                        (
                            powerRecordPtr_,
                            powerRecordPtr_.size() - firstNeeded,
                            firstNeeded
                        )
                    );
                }

                externalSourceModulation_ = externalSourceModulation_*
                (
                    1.
                  + modulationFactor_*(powerTarget_ - powerDelayed)
                   /powerTarget_*mesh_.time().deltaT().value()
                );
            }
        }

        // Update source strength
        externalSourcePower_ =
            externalSourcePowerRef_*externalSourceModulation_;

        setBeamParameters();
    }
    else
    {
        externalSourcePower_ = 0.0;
    }

    // Update decayPower_, if available
    if (decayPowerTimeProfile_.valid())
    {
        decayPower_ = decayPowerTimeProfile_.value(timeOutput);
    }

    // Update fissionPower_ and precursorPowers_ via actual pointKinetics
    // model

    // Update old time step values if time step has changed
    if (timeIndex_ != mesh_.time().timeIndex())
    {
        timeIndex_ = mesh_.time().timeIndex();
        powerOld_ = power_;
        fissionPowerOld_ = fissionPower_;
        for (int i=0; i<delayedGroups_; i++)
        {
            precursorPowersOld_[i] = precursorPowers_[i];
        }
        externalSourcePowerOld_ = externalSourcePower_;
    }
    // +1 for fissionPower; +1 for external source
    label n(delayedGroups_+1+1);
    scalar dt(mesh_.time().deltaT().value());

    // Coefficient matrix, source, solution field
    SquareMatrix<scalar> A(n, 0.0);
    List<scalar> B(n, 0.0);
    List<scalar> x(n, 0.0);

    // First line of matrix has the coefficients of the discretized power
    // differential equation, the first element of the solution vector is
    // the power, the last element is the external source power
    A[0][0] =
        1.0/dt
      - (totalReactivity_-subcriticalIndex_-beta_)/promptGenerationTime_;
    for (int i = 1; i < n-1; i++)
    {
        A[0][i] = -lambdas_[i-1];
        B[0] = fissionPowerOld_/dt;
    }
    // External Source
    A[0][n-1] = -1/promptGenerationTime_;
    A[n-1][n-1] = 1.0/dt;
    B[n-1] = externalSourcePowerOld_/dt;

    // Rest of the matrix for the precursor coefficients
    for (int i = 1; i < n-1; i++)
    {
        A[i][0] = -betas_[i-1]/promptGenerationTime_;
        A[i][i] = 1.0/dt + lambdas_[i-1];
        B[i] = precursorPowersOld_[i-1]/dt;
    }

    // Solve
    solve(x, A, B);
    fissionPower_ = x[0];
    for (int i=1; i<n-1; i++)
    {
        precursorPowers_[i-1] = x[i];
    }

    // Update total power
    power_ = fissionPower_ + decayPower_;

    // Re-scale fluxes, precursors by change in fissionPower
    scalar fluxScaleFactor = fissionPower_/fissionPowerOld_;

    for (int i = 0; i < energyGroups_; i++)
    {
        fluxes_[i] *= fluxScaleFactor;
        fluxes_[i].correctBoundaryConditions();
    }
    oneGroupFlux_ *= fluxScaleFactor;
    oneGroupFlux_.correctBoundaryConditions();

    // Re-scale powerDensity by change in total power
    scalar powerDensityScaleFactor = power_/powerOld_;
    powerDensity_ *= powerDensityScaleFactor;
    powerDensity_.correctBoundaryConditions();
    secondaryPowerDensity_ *= powerDensityScaleFactor;
    secondaryPowerDensity_.correctBoundaryConditions();

    // Only possible to re-scale precursors if they were initially present.
    // The loop runs over prec_ (forAllIter), since delayedGroups_ need not
    // equal the length of the prec_ PtrList
    int i = 0;
    forAllIter
    (
        PtrList<volScalarField>,
        prec_,
        iter
    )
    {
        if (precursorPowersOld_[i] != 0)
        {
            volScalarField& precursori(iter());
            precursori *= precursorPowers_[i]/precursorPowersOld_[i];
        }
        i++;
    }

    // Keep the restart state in reactorState current. reactorState is
    // AUTO_WRITE: whenever it is written with the fields (at the end of a
    // written time step, or by a writeNow), it holds the values of the last
    // solve
    setRestartState();

    if (nuclearData_.found("updatePowerFields"))
    {
        const dictionary& subDict = nuclearData_.subDict("updatePowerFields");
        wordList regions = subDict.toc();
        forAll(regions, regI)
        {
            word fieldName = subDict.get<word>(regions[regI]);
            const dynamicFvMesh& regionMesh =
                mesh_.time().lookupObject<dynamicFvMesh>(regions[regI]);
            volScalarField& powerField =
                regionMesh.lookupObjectRef<volScalarField>(fieldName);
            powerField *= powerDensityScaleFactor;
        }
    }

    Info << endl << "pointKinetics: " << endl;
    printInfo(values, terms);
}


void Foam::solvers::pointKineticNeutronics::solveLiquidFuel()
{
    // Get solution control
    const dictionary& neutronTransport =
        mesh_.solutionDict().subDict("neutronTransport");

    scalar neutronIterationResidual =
        neutronTransport.getOrDefault<scalar>
        (
            "neutronIterationResidual",
            0.00001
        );
    int maxNeutronIterations =
        neutronTransport.getOrDefault<int>("maxNeutronIterations", 10);

    // Update reactivity coefficients
    const feedbackFieldValues values(computeFeedbackFieldValues());

    // Update old time step values if time step has changed
    if (timeIndex_ != mesh_.time().timeIndex())
    {
        timeIndex_ = mesh_.time().timeIndex();
        powerOld_ = power_;
        fissionPowerOld_ = fissionPower_;
    }

    scalar dt(mesh_.time().deltaT().value());

    // prepare fields necessary to weight precursors
    PtrList<scalar> weightedPrec(delayedGroups_);

    // Iterate precursors and power till sufficiently small prec residual
    int neutroIter = 0;
    scalar neutroResidual = 0.0;

    // Reference feedback state (reference temperatures/densities and the
    // precursor-equilibrium reactivity) is established/loaded at the first
    // step of every run, independently of initPrecursorsLiquidFuel_. This
    // mirrors the solid-fuel path (solveSolidFuel) and, together with the
    // reads below, allows a restart to recover these cheap scalars from
    // reactorState without repeating the expensive equilibrium precursor
    // solve.
    bool initReferenceState =
        (mesh_.time().timeIndex() == mesh_.time().startTimeIndex()+1);

    // Whether to (re)compute the equilibrium precursor distribution via the
    // pseudo time-stepping solve below. This is the expensive step (the
    // ~hours process) and is only performed on explicit request.
    bool initialize = initPrecursorsLiquidFuel_ && initReferenceState;

    // The references are established at the first solve of the run only:
    // the next Picard sweeps of the first time step would otherwise read
    // them back from reactorState, rounded to writePrecision by
    // dictionary::set
    if (initReferenceState && !feedbackRefsSet_)
    {
        feedbackRefsSet_ = true;

        // TFuelRef limited as it appears in a fraction denominator if doing
        // fastNeutrons (for the Doppler coeff)

        TFuelRef_ =
            reactorState_.getOrDefault<scalar>("TFuelRef", values.TFuelValue);

        TCladRef_ =
            reactorState_.getOrDefault<scalar>("TCladRef", values.TCladValue);

        TCoolRef_ =
            reactorState_.getOrDefault<scalar>("TCoolRef", values.TCoolValue);

        rhoCoolRef_ =
            reactorState_.getOrDefault<scalar>
            (
                "rhoCoolRef",
                values.rhoCoolValue
            );

        TStructRef_ =
            reactorState_.getOrDefault<scalar>
            (
                "TStructRef",
                values.TStructValue
            );

        TStructMechRef_ =
            reactorState_.getOrDefault<scalar>
            (
                "TStructMechRef",
                values.TStructMechValue
            );

        TDrivelineRef_ =
            reactorState_.getOrDefault<scalar>
            (
                "TDrivelineRef",
                values.TDrivelineValue
            );

        // Since a T*Ref_ are scalars, the value inside the dictionary is not
        // updated at runTime automatically. The line below resets the SCALAR
        // IN THE DICTIONARY at runTime so that the dictionary is written with
        // the updated value.
        reactorState_.set("TFuelRef", TFuelRef_);
        reactorState_.set("TCladRef", TCladRef_);
        reactorState_.set("TCoolRef", TCoolRef_);
        reactorState_.set("rhoCoolRef", rhoCoolRef_);
        reactorState_.set("TStructRef", TStructRef_);
        reactorState_.set("TStructMechRef", TStructMechRef_);
        reactorState_.set("TDrivelineRef", TDrivelineRef_);

        // Load the precursor-equilibrium reactivity persisted by a previous
        // initialization run. When it is present (a restart from a run that
        // computed it) it is read back here, so the transient can start from
        // the correct steady state without redoing the equilibrium precursor
        // solve. When it is absent and we are not about to compute it now,
        // the transient would start from a non-critical state: warn the
        // user.
        if (reactorState_.found("precEquilibriumReactivity"))
        {
            precEquilibriumReactivity_ =
                reactorState_.get<scalar>("precEquilibriumReactivity");
        }
        else if (!initialize)
        {
            WarningInFunction
                << "precEquilibriumReactivity not found in reactorState "
                << "while initPrecursorsLiquidFuel is false. The precursor "
                << "equilibrium state has never been computed, so this "
                << "liquid-fuel transient will start from a non-equilibrium "
                << "(non-critical) condition. Run once with "
                << "initPrecursorsLiquidFuel = true to generate it, then "
                << "restart with the flag off to reuse it." << endl;
        }
    }

    const reactivityTerms terms(correctReactivity(values));

    // Get current simulation time
    const scalar timeOutput(mesh_.time().timeOutputValue());

    // Update decayPower_, if available
    if (decayPowerTimeProfile_.valid())
    {
        decayPower_ = decayPowerTimeProfile_.value(timeOutput);
    }

    // Correct the diffusion coefficient and flux
    liquidFuelFields().correctDiffusivity(ScNo_, rhoCool_);
    updatePrecursorFlux();

    // Liquid-fuel fields of the precursor equations below
    const volScalarField& alpha = liquidFuelFields().alpha();
    const surfaceScalarField& phi = liquidFuelFields().phi();
    const volScalarField& diffCoeffPrec = liquidFuelFields().diffCoeffPrec();

    // Calc equilibrium precPK at the steady-state using pseudo time stepping
    if (initialize)
    {
        // Determine maximum number of iterations among precursors
        label maxPseudo(0);
        for (label i = 0; i < pseudoTimeSteps_.size(); ++i)
        {
            maxPseudo = max(maxPseudo, pseudoTimeSteps_[i]);
        }

        if (maxPseudo > 0)
        {
            scalarList finalPseudoResiduals(delayedGroups_, -1.0);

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
            PtrList<volScalarField> precPKStarOld(delayedGroups_);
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

                    fvMatrix<scalar> precEq
                    (
                        fvm::Sp
                        (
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
                                lambdas_[precI]
                            )*alpha,
                            precPKStar_[precI]
                        )
                      - isFuel_*initOneGroupFluxN_
                       *dimensionedScalar("", dimPower, fissionPower_)
                       *betas_[precI]
                       /dimensionedScalar("", dimTime, promptGenerationTime_)
                      + fvm::div
                        (
                            phi,
                            precPKStar_[precI],
                            "div(phi_,precStar_)"
                        )
                        // Continuity correction for non-conservative phi_
                        // (see updatePrecursorFlux()). Implicit (Sp) to
                        // keep the matrix diagonally dominant with upwind.
                        // alpha is fixed here, so no ddt(alpha) term.
                      - fvm::Sp(fvc::div(phi), precPKStar_[precI])
                      - fvm::laplacian
                        (
                            fvc::interpolate(alpha)
                           *fvc::interpolate(diffCoeffPrec),
                            precPKStar_[precI]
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
                fvMatrix<scalar> precEq
                (
                    fvm::Sp
                    (
                        dimensionedScalar
                        (
                            "",
                            dimless/dimTime,
                            lambdas_[precI]
                        )*alpha,
                        precPKStar_[precI]
                    )
                  - isFuel_*initOneGroupFluxN_
                   *dimensionedScalar("", dimPower, fissionPower_)
                   *betas_[precI]
                   /dimensionedScalar("", dimTime, promptGenerationTime_)
                  + fvm::div(phi, precPKStar_[precI], "div(phi_,precStar_)")
                    // Continuity correction, as above. Must be implicit:
                    // this is a single solve, so an explicit part would be
                    // evaluated from the initial guess.
                  - fvm::Sp(fvc::div(phi), precPKStar_[precI])
                  - fvm::laplacian
                    (
                        fvc::interpolate(alpha)
                       *fvc::interpolate(diffCoeffPrec),
                        precPKStar_[precI]
                    )
                );
                precEq.solve();
                precPKStar_[precI].storePrevIter();
            }
        }
    }

    // Calc beta for liquid fuel
    liquidFuelBeta_ *= 0.0;
    forAll(precPKStar_, precI)
    {
        // Convert to precs per total volume
        precPK_[precI] = precPKStar_[precI]*alpha;
        precPK_[precI].correctBoundaryConditions();

        weightedPrec.set
        (
            precI,
            new scalar
            (
                fvc::domainIntegrate
                (
                    initOneGroupFluxN_*precPK_[precI]
                ).value()/domainIntegratedInitOneGroupFluxN_
            )
        );

        liquidFuelBeta_ +=
            weightedPrec[precI]*lambdas_[precI]*promptGenerationTime_
           /fissionPowerOld_;
    }

    // Calc the precEquilibriumReactivity
    if (initialize)
    {
        precEquilibriumReactivity_ = 0.0;
        precEquilibriumReactivity_ += beta_;
        precEquilibriumReactivity_ -= liquidFuelBeta_;

        // Persist it in reactorState (AUTO_WRITE) so a later restart can
        // reload it (see the reference-state block above) instead of
        // recomputing the equilibrium precursor distribution.
        reactorState_.set
        (
            "precEquilibriumReactivity",
            precEquilibriumReactivity_
        );

        // totalReactivity_ with the new precEquilibriumReactivity_; the
        // log below shows the terms of the first call
        correctReactivity(values);
    }

    Info << "Beta[pcm] =  " << beta_*1e+5 << nl << endl;
    Info << "liquidFuelBeta[pcm] =  " << liquidFuelBeta_*1e+5 << nl << endl;
    Info << "precEquilibriumReactivity[pcm] =  "
         << precEquilibriumReactivity_*1e+5 << nl << endl;

    do
    {
        Info << "Neutron iteration no:  " << neutroIter << nl << endl;

        // Solve for precursors
        neutroResidual = 0.0;

        forAll(precPK_, precI)
        {
            // Solve precursors
            fvMatrix<scalar> precEq
            (
                fvm::ddt(alpha, precPKStar_[precI])
              + fvm::Sp
                (
                    dimensionedScalar("", dimless/dimTime, lambdas_[precI])
                   *alpha,
                    precPKStar_[precI]
                )
              - isFuel_*initOneGroupFluxN_
               *dimensionedScalar("", dimPower, fissionPower_)*betas_[precI]
               /dimensionedScalar("", dimTime, promptGenerationTime_)
              + fvm::div(phi, precPKStar_[precI], "div(phi_,precStar_)")
                // Continuity correction, including ddt(alpha). Combined
                // with fvm::ddt(alpha, C) this gives alpha*ddt(C), as in
                // boundedDdtScheme.
              - fvm::Sp
                (
                    fvc::ddt(alpha) + fvc::div(phi),
                    precPKStar_[precI]
                )
              - fvm::laplacian
                (
                    fvc::interpolate(alpha)*fvc::interpolate(diffCoeffPrec),
                    precPKStar_[precI]
                )
            );

            scalar initRes = precEq.solve().max().initialResidual();
            neutroResidual = max(neutroResidual, initRes);

            // Convert to precs per total volume
            precPK_[precI] = precPKStar_[precI]*alpha;
            precPK_[precI].correctBoundaryConditions();

            // Calculate weighted precursors to be fed to power equation
            weightedPrec.set
            (
                precI,
                new scalar
                (
                    fvc::domainIntegrate
                    (
                        initOneGroupFluxN_*precPK_[precI]
                    ).value()/domainIntegratedInitOneGroupFluxN_
                )
            );
        }

        // Calc power
        scalar sumPrecLamda = 0.0;
        forAll(precPK_, precI)
        {
            sumPrecLamda += weightedPrec[precI]*lambdas_[precI];
        }

        fissionPower_ = (fissionPowerOld_/dt+sumPrecLamda)/
        (
            1.0/dt - (totalReactivity_-beta_)/promptGenerationTime_
        );
        power_ = fissionPower_ + decayPower_;

        Info<< "Intermediate Fission Power for the next iteration in the "
            << "precursors equation[W] =  " << fissionPower_ << nl << endl;

        neutroIter++;

        // Some info on iterations
        Info<< "neutroResidual (neutroIter: " << neutroIter << "): "
            << neutroResidual << endl;
    }
    while
    (
        (neutroResidual > neutronIterationResidual)
     && (neutroIter < maxNeutronIterations)
    );

    // Re-scale fluxes by change in fissionPower
    scalar fluxScaleFactor = fissionPower_/fissionPowerOld_;

    for (int i = 0; i < energyGroups_; i++)
    {
        fluxes_[i] *= fluxScaleFactor;
        fluxes_[i].correctBoundaryConditions();
    }

    oneGroupFlux_ *= fluxScaleFactor;
    oneGroupFlux_.correctBoundaryConditions();

    // Re-scale powerDensity by change in total power
    scalar powerDensityScaleFactor = power_/powerOld_;

    powerDensity_ *= powerDensityScaleFactor;
    powerDensity_.correctBoundaryConditions();
    secondaryPowerDensity_ *= powerDensityScaleFactor;
    secondaryPowerDensity_.correctBoundaryConditions();

    if (nuclearData_.found("updatePowerFields"))
    {
        const dictionary& subDict = nuclearData_.subDict("updatePowerFields");
        wordList regions = subDict.toc();
        forAll(regions, regI)
        {
            word fieldName = subDict.get<word>(regions[regI]);
            const dynamicFvMesh& regionMesh =
                mesh_.time().lookupObject<dynamicFvMesh>(regions[regI]);
            volScalarField& powerField =
                regionMesh.lookupObjectRef<volScalarField>(fieldName);
            powerField *= powerDensityScaleFactor;
        }
    }

    // Keep the restart state in reactorState current. reactorState is
    // AUTO_WRITE: whenever it is written with the fields (at the end of a
    // written time step, or by a writeNow), it holds the values of the last
    // solve
    setRestartState();

    Info << endl << "pointKinetics: " << endl;
    printInfo(values, terms);
}


void Foam::solvers::pointKineticNeutronics::printInfo
(
    const feedbackFieldValues& values,
    const reactivityTerms& terms
) const
{
    Info<< "    totalPower = " << power_ << " W" << nl
        << "    -> fission = " << fissionPower_ << " W" << nl
        << "    -> decay   = " << decayPower_ << " W" << nl
        << "    totalReactivity   = " << (totalReactivity_*1e5) << " pcm"
        << nl
        << "    -> extReactivity  = " << (terms.externalReactivity*1e5)
        << " pcm" << nl
        << "    -> Doppler (fast) = " << (terms.DopplerReactivity*1e5)
        << " pcm" << nl
        << "    -> TFuel          = " << (terms.TFuelReactivity*1e5)
        << " pcm" << nl
        << "    -> TClad          = " << (terms.TCladReactivity*1e5)
        << " pcm" << nl
        << "    -> TCool          = " << (terms.TCoolReactivity*1e5)
        << " pcm" << nl
        << "    -> rhoCool        = " << (terms.rhoCoolReactivity*1e5)
        << " pcm" << nl
        << "    -> TStruct        = " << (terms.TStructReactivity*1e5)
        << " pcm" << nl
        << "    -> TStructMech    = " << (terms.TStructMechReactivity*1e5)
        << " pcm" << nl
        << "    -> driveline      = " << (terms.drivelineReactivity*1e5)
        << " pcm" << nl
        << "    -> Boron          = " << (terms.boronReactivity*1e5)
        << " pcm"
        << endl;

    if (externalSourceNeutronics_)
    {
        Info<< "    -> subcriticalIdx = " << (subcriticalIndex_*1e5) << " pcm"
            << nl
            << "    extSrcPower         = " << externalSourcePower_ << " W"
            << nl
            << "    extSrcBeamPower     = " << externalSourceBeamPower_
            << " W" << nl
            << "    extSrcBeamIntensity = "
            << externalSourceBeamIntensity_*1.602176634e-19 << " A" << nl
            << "    extSrcModulation    = " << externalSourceModulation_
            << endl;
    }

    if (liquidFuel_)
    {
        Info<< "    Initial reactivity loss due to delayed neutron precursors "
            << "movement = " << (precEquilibriumReactivity_*1e5) << " pcm"
            << nl
            << "    Estimated Beta including DNP recirculation = "
            << (liquidFuelBeta_*1e5) << " pcm"
            << endl;
    }

    if (this->get<bool>("GEM"))
    {
        Info<< "    -> GEM            = " << (terms.GEMReactivity*1e5)
            << " pcm" << endl;
    }

    Info<< "    TFuel = " << values.TFuelValue << " K" << nl
        << "    TClad = " << values.TCladValue << " K" << nl
        << "    TCool = " << values.TCoolValue << " K" << nl
        << "    rhoCool = " << values.rhoCoolValue << " kg/m3" << nl
        << "    TStruct = " << values.TStructValue << " K" << nl
        << "    TStructMech = " << values.TStructMechValue << " K" << nl
        << "    driveline (T, exp) = " << values.TDrivelineValue << " K, "
        << terms.drivelineExpValue << " m"
        << endl;

    if (this->get<bool>("GEM"))
    {
        Info<< "    GEMSodiumLevel = " << terms.GEMSodiumLevel << " m" << endl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::pointKineticNeutronics::pointKineticNeutronics
(
    dynamicFvMesh& mesh
)
:
    neutronics(mesh, true),
    nuclearData_
    (
        IOobject
        (
            "nuclearData",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    restart_(reactorState_.found("fissionPower", keyType::LITERAL)),
    power_(reactorState_.get<scalar>("power")),
    fissionPower_
    (
        restart_ ? reactorState_.get<scalar>("fissionPower") : power_
    ),
    decayPower_(0.0),
    decayPowerTimeProfile_
    (
        reactorState_,
        "decayPowerTimeProfile",
        mesh.time()
    ),
    externalReactivityTimeProfile_
    (
        nuclearData_,
        "externalReactivityTimeProfile",
        mesh.time()
    ),
    externalSourceMode_
    (
        externalSource_.lookupOrDefault<word>("externalSourceMode", "")
    ),
    subcriticalIndex_
    (
        reactorState_.lookupOrDefault<scalar>("subcriticalIndex", 0.0)
    ),
    ksrc_
    (
        reactorState_.lookupOrDefault<scalar>("ksrc", 1.0)
    ),
    nuFission_
    (
        nuclearData_.lookupOrDefault<scalar>("nuFission", 0.0)
    ),
    energyPerFission_
    (
        nuclearData_.lookupOrDefault<scalar>("energyPerFission", 0.0)
    ),
    intrinsicGain_(0.0),
    externalSourceModulation_
    (
        restart_
      ? reactorState_.getOrDefault<scalar>
        (
            "externalSourceModulation",
            1.0,
            keyType::LITERAL
        )
      : 1.0
    ),
    externalSourcePower_(0.0),
    externalSourcePowerOld_(0.0),
    externalSourcePowerRef_(0.0),
    externalSourceBeamPower_(0.0),
    externalSourceBeamIntensity_(0.0),
    powerTarget_
    (
        restart_
      ? reactorState_.getOrDefault<scalar>
        (
            "powerTarget",
            power_,
            keyType::LITERAL
        )
      : power_
    ),
    modulationFactor_
    (
        externalSource_.lookupOrDefault<scalar>("modulationFactor", 0.0)
    ),
    powerModulationDelay_
    (
        externalSource_.lookupOrDefault<scalar>("powerModulationDelay", 0.0)
    ),
    precEquilibriumReactivity_(0.0),
    liquidFuelBeta_(0.0),
    totalReactivity_(0.0),
    promptGenerationTime_(nuclearData_.get<scalar>("promptGenerationTime")),
    beta_(0.0),
    betas_
    (
        nuclearData_.get<scalarList>("Beta") // ...
    ),
    lambdas_
    (
        nuclearData_.get<scalarList>("lambda") // ... ...
    ),
    precursorPowers_
    (
        readReactorStateList<scalarList>
        (
            reactorState_,
            "precursorPowers",
            scalarList(betas_.size(), 0.0)
        )
    ),
    delayedGroups_(betas_.size()),
    timeIndex_(mesh.time().timeIndex()),
    powerOld_(power_),
    fissionPowerOld_(fissionPower_),
    precursorPowersOld_(precursorPowers_),
    defaultPrec_
    (
        IOobject
        (
            "defaultPrec",
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless/dimVol, 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),
    coeffTFuel_
    (
        nuclearData_.get<scalar>("feedbackCoeffTFuel")
    ),
    coeffTClad_
    (
        nuclearData_.get<scalar>("feedbackCoeffTClad")
    ),
    coeffTCool_
    (
        nuclearData_.get<scalar>("feedbackCoeffTCool")
    ),
    coeffRhoCool_
    (
        nuclearData_.get<scalar>("feedbackCoeffRhoCool")
    ),
    coeffTStruct_
    (
        nuclearData_.get<scalar>("feedbackCoeffTStruct")
    ),
    coeffTStructMech_
    (
        nuclearData_.get<scalar>("feedbackCoeffTStructMech")
    ),
    coeffDrivelineExp_
    (
        nuclearData_.get<scalar>("absoluteDrivelineExpansionCoeff")
    ),
    boronReactivityTimeProfile_
    (
        nuclearData_,
        "boronReactivityTimeProfile",
        mesh.time()
    ),
    TFuelRef_(0.0),
    TCladRef_(0.0),
    TCoolRef_(0.0),
    rhoCoolRef_(0.0),
    TStructRef_(0.0),
    TStructMechRef_(0.0),
    TDrivelineRef_(0.0),
    feedbackRefsSet_(false),
    initOneGroupFlux_
    (
        IOobject
        (
            "initOneGroupFlux",
            mesh.time().timeName(),
            mesh,
            //  Liquid fuel: the flux shape of the precursor source, part of
            //  the restart state
            liquidFuel_ ? IOobject::READ_IF_PRESENT : IOobject::NO_READ,
            liquidFuel_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
        ),
        oneGroupFlux_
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
    domainIntegratedInitOneGroupFluxN_(fvc::domainIntegrate(sqr(initOneGroupFluxN_)).value()),
    energyGroups_(0),
    fluxes_(0),
    prec_(0),
    precPK_(delayedGroups_),
    precPKStar_(delayedGroups_),
    fastNeutrons_
    (
        this->get<bool>("fastNeutrons")
    ),
    coeffDoppler_
    (
        nuclearData_.get<scalar>("feedbackCoeffDoppler")
    ),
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
    fuelFeedbackCellField_
    (
        IOobject
        (
            "pointKinetics.fuelFeedbackCellField",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless, 0)
    ),
    coolFeedbackCellField_
    (
        IOobject
        (
            "pointKinetics.coolFeedbackCellField",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless, 0)
    ),
    structFeedbackCellField_
    (
        IOobject
        (
            "pointKinetics.structFeedbackCellField",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless, 0)
    ),
    structMechFeedbackCellField_
    (
        IOobject
        (
            "pointKinetics.structMechFeedbackCellField",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless, 0)
    ),
    drivelineFeedbackCellField_
    (
        IOobject
        (
            "pointKinetics.drivelineFeedbackCellField",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimless, 0)
    ),
    controlRodReactivityMap_
    (
        nuclearData_.lookupOrDefault<List<Pair<scalar>>>
        (
            "controlRodReactivityMap",
            List<Pair<scalar>>()
        )
    ),
    ScNo_
    (
        this->lookupOrDefault<scalar>("ScNo", 1.0)
    ),
    initPrecursorsLiquidFuel_
    (
        this->lookupOrDefault<bool>("initPrecursorsLiquidFuel", false)
    ),
    pseudoTimeSteps_(),
    pseudoTimeStepSizes_(),
    pseudoTimeRelaxations_(),
    GEMReactivityMap_
    (
        nuclearData_.lookupOrDefault<List<Pair<scalar>>>
        (
            "GEMReactivityMap",
            List<Pair<scalar>>()
        )
    ),
    phiOrig_(nullptr),
    intPhiRef_
    (
        restart_
      ? reactorState_.getOrDefault<scalar>
        (
            "GEMReferenceFlow",
            0,
            keyType::LITERAL
        )
      : 0
    ),
    intPhiRefRestored_
    (
        restart_ && reactorState_.found("GEMReferenceFlow", keyType::LITERAL)
    ),
    phiFaces_(0),
    phiPatches_(0),
    phiMagSf_(0)
{
    //  isFuel_ must be set before any setInitOneGroupFlux() call below, since
    //  the fuel-masked normalisation integral (domainIntegratedInitOneGroupFluxN_)
    //  depends on it.
    setCellField
    (
        isFuel_,
        "fuelZones"
    );

    //  Cannot work in eigenvalue mode for obvious reasons, it makes no sense
    if (eigenvalueNeutronics_)
    {
        FatalErrorInFunction
            << "pointKinetics model incompatible with eigenvalueNeutronics"
            << exit(FatalError);
    }

    //  Check if decay power provided. On a restart the fission power was read
    //  from reactorState, not recomputed as power - decay power
    if (decayPowerTimeProfile_.valid())
    {
        const scalar& t(mesh_.time().timeOutputValue());
        decayPower_ = decayPowerTimeProfile_.value(t);
        if (!restart_)
        {
            fissionPower_ = power_ - decayPower_;
        }
        fissionPowerOld_ = fissionPower_;
    }

    if (liquidFuel_)
    {
        Info<< "Point kinetics with liquid fuel:" << nl
            << tab << "Schmidt number: " << ScNo_ << nl
            << tab << "Initialize precursor: " << (initPrecursorsLiquidFuel_ ? "true" : "false") << nl
            << endl;

        createLiquidFuelTransport
        (
            neutronicsModels::liquidFuelTransport::options
            {
                IOobject::AUTO_WRITE,         // alphaWrite
                IOobject::READ_IF_PRESENT,    // alphatRead
                IOobject::AUTO_WRITE,         // alphatWrite
                nuclearData_.getOrDefault<dimensionedScalar>
                (
                    "mu",
                    dimensionedScalar("", dimMass/dimLength/dimTime, 0.0)
                )
            }
        );
    }

    //  Check that provided power is > 0
    if (power_ <= 0)
    {
        FatalErrorInFunction
            << "Set power > 0 !"
            << exit(FatalError);
    }

    //  Check that provided promptGenerationTime is > 0
    if (promptGenerationTime_ <= 0)
    {
        FatalErrorInFunction
            << "Set promptGenerationTime > 0 !"
            << exit(FatalError);
    }

    //  Create fluxes_ PtrList. If pre-existing flux fields exist in the start
    //  time folder, read those and determine the number of energy groups. If
    //  they do not exist, read the number of energy groups from nuclearData
    //  and create the corresponding number of flux fields, scaled so to add
    //  up to oneGroupFlux (if it does not exist, defaults to 1/m2/s). If
    //  the energyGroups keyword is not found, deafults to only one energy
    //  group. Again, most of this has nothing to do with the pointKinetics
    //  model iteself (there is no energy dependence), but it is used to
    //  scale all the fluxes according to pointKinetic results.
    //  On a restart, the oneGroupFlux read from the restart time is the state
    //  of the interrupted run: it is neither reset by initialOneGroupFluxByZone
    //  nor rebuilt as the sum of the group fluxes (rescaled one by one, their
    //  sum differs from it by round-off)
    IOobject oneGroupFluxHeader
    (
        "oneGroupFlux",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );
    const bool restartFlux
    (
        restart_ && oneGroupFluxHeader.typeHeaderOk<volScalarField>(true)
    );

    while (true)
    {
        word fluxName = "flux"+Foam::name(energyGroups_);

        IOobject fluxHeader
        (
            fluxName,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ
        );

        if (fluxHeader.typeHeaderOk<volScalarField>(true))
        {
            fluxes_.append
            (
                new volScalarField
                (
                    IOobject
                    (
                        fluxName,
                        mesh.time().timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh
                )
            );
            energyGroups_++;
        }
        else
        {
            break;
        }
    }
    if (fluxes_.size() == 0)
    {
        //  One group flux is init from this dict ONLY IF no existing flux
        //  files are already present (otherwise it is just reconstructed
        //  from the sum of those)
        if (nuclearData_.found("initialOneGroupFluxByZone") && !restartFlux)
        {
            const dictionary& initialOneGroupFluxes
            (
                nuclearData_.subDict("initialOneGroupFluxByZone")
            );
            oneGroupFlux_ *= 0.0;
            forAllConstIter
            (
                dictionary,
                initialOneGroupFluxes,
                iter
            )
            {
                DynamicList<label> cells(0);
                word zoneName(iter->keyword());
                scalar initialOneGroupFlux
                (
                    initialOneGroupFluxes.get<scalar>(zoneName)
                );
                forAllConstIter
                (
                    DynamicList<label>,
                    mesh.cellZones()[zoneName],
                    cIter
                )
                {
                    cells.append(*cIter);
                }
                forAll(cells, i)
                {
                    oneGroupFlux_[cells[i]] = initialOneGroupFlux;
                }
            }
            oneGroupFlux_.correctBoundaryConditions();
            setInitOneGroupFlux();
        }

        energyGroups_ =
            nuclearData_.lookupOrDefault<scalar>("energyGroups", 1);

        for (int i = 0; i < energyGroups_; i++)
        {
            fluxes_.append
            (
                new volScalarField
                (
                    IOobject
                    (
                        "flux"+Foam::name(i),
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        (
                            energyGroups_ == 1 ?
                            IOobject::NO_WRITE :
                            IOobject::AUTO_WRITE
                        )
                    ),
                    (1.0/energyGroups_)*oneGroupFlux_
                )
            );
            fluxes_[i].correctBoundaryConditions();
        }
    }
    else if (!restartFlux)
    {
        oneGroupFlux_ *= 0.0;
        forAllConstIter
        (
            PtrList<volScalarField>,
            fluxes_,
            iter
        )
        {
            const volScalarField& fluxi(iter());
            oneGroupFlux_ += fluxi;
        }
        oneGroupFlux_.correctBoundaryConditions();

    }
    //  Update the initOneGroupFlux related quantities after possible
    //  changes in the oneGroupFlux. On a restart of a liquid-fuel transient,
    //  initOneGroupFlux (the flux shape of the precursor source) was read from
    //  the restart time instead: only the derived quantities are updated
    //  (they need isFuel_, which the member initializers cannot use)
    IOobject initOneGroupFluxHeader
    (
        "initOneGroupFlux",
        mesh.time().timeName(),
        mesh,
        IOobject::NO_READ
    );
    if
    (
        !restart_
     || !liquidFuel_
     || !initOneGroupFluxHeader.typeHeaderOk<volScalarField>(true)
    )
    {
        setInitOneGroupFlux();
    }
    else
    {
        normaliseInitOneGroupFlux();
    }

    //  Read real precursors if present, they only get re-scaled by
    //  pointKinetic results
    label i = 0;
    while (true)
    {
        word precName = "prec"+Foam::name(i);

        IOobject precHeader
        (
            precName,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ
        );

        if (precHeader.typeHeaderOk<volScalarField>(true))
        {
            prec_.append
            (
                new volScalarField
                (
                    IOobject
                    (
                        precName,
                        mesh.time().timeName(),
                        mesh,
                        IOobject::MUST_READ,
                        IOobject::AUTO_WRITE
                    ),
                    mesh
                )
            );
            i++;
        }
        else
        {
            break;
        }
    }

    forAll(precPK_,precI)
    {
        if(liquidFuel_)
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
                    //chenge the precursors units to power for PK calculations
                    defaultPrec_ //* dimensionedScalar("", dimPower, 1.0)
                )
            );
            precPK_[precI].dimensions().reset(defaultPrec_.dimensions()*dimPower);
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
                    //chenge the precursors units to power for PK calculations
                    defaultPrec_ //* dimensionedScalar("", dimPower, 1.0)
                )
            );
            precPKStar_[precI].dimensions().reset(defaultPrec_.dimensions()*dimPower);
        }
        else
        {
            precPK_.set(precI, nullptr);
            precPKStar_.set(precI, nullptr);
        }

    }

    //  Set precursorPowers so that, if they are not found in reactorState, the
    //  system starts from a steady-state.
    if (!reactorState_.found("precursorPowers"))
    {
        for (int i = 0; i < delayedGroups_; i++)
        {
            precursorPowers_[i] =
                (betas_[i]*fissionPower_)/(lambdas_[i]*promptGenerationTime_);
        }
    }
    else if (precursorPowers_.size() != delayedGroups_)
    {
        FatalIOErrorInFunction(reactorState_)
            << "precursorPowers has " << precursorPowers_.size()
            << " entries, Beta has " << delayedGroups_ << nl
            << exit(FatalIOError);
    }

    //  Set variables from externalSource file
    if (externalSourceNeutronics_)
    {
        nuSource_ = externalSource_.lookupOrDefault<scalar>("nuSource", 0.0);

        beamEnergy_ = externalSource_.lookupOrDefault<scalar>("beamEnergy", 0.0);

        //  Check external source mode key word
        std::vector<word> externalSourceModeCases({
            "transient", "powerMonitoring"
        });
        if (
            std::find(externalSourceModeCases.begin(), externalSourceModeCases.end(), externalSourceMode_)
            == externalSourceModeCases.end()
        ) {
            FatalErrorInFunction
                << externalSourceMode_ << " is not an allowed key word. "
                << "Please use for externalSourceMode:\n"
                << "  transient       : user modulation of the source\n"
                << "  powerMonitoring : source power modulation to keep subcritical power constant"
                << exit(FatalError);
        }

        //  The power record of powerMonitoring is empty at a fresh start and
        //  read back from reactorState on a restart (see setRestartState)
        if (externalSourceMode_ == "powerMonitoring")
        {
            powerRecordPtr_.clear();
            if (restart_)
            {
                powerRecordPtr_ =
                    readReactorStateList<List<Tuple2<scalar, scalar>>>
                    (
                        reactorState_,
                        "powerRecord",
                        List<Tuple2<scalar, scalar>>()
                    );
            }
        }

        //  Intrinsic gain computation
        if (nuFission_ > 0 && beamEnergy_ > 0)
        {
            intrinsicGain_ = energyPerFission_*nuSource_ / (nuFission_*beamEnergy_);
        }
        else if (nuFission_ < 0 || beamEnergy_ < 0 || energyPerFission_ < 0 || nuSource_ < 0)
        {
            FatalErrorInFunction
                << "nuFission, beamEnergy, energyPerFission and nuSource must be positive !"
                << exit(FatalError);
        }

        //  Subcriticality factors computation
        const bool isKsrcDefined = reactorState_.found("ksrc");
        const bool isSubcriticalIndexDefined = reactorState_.found("subcriticalIndex");
        if (!isKsrcDefined && isSubcriticalIndexDefined)
        {
            ksrc_ = 1. / (subcriticalIndex_ + 1.);
        }
        else if (isKsrcDefined && !isSubcriticalIndexDefined)
        {
            subcriticalIndex_ = (1. - ksrc_) / ksrc_;
        }

        //  External source power computation for steady-state configuration.
        //  On a restart the reference is read back from reactorState: it
        //  refers to the fission power at the start of the transient, not to
        //  the one at the restart time
        if (subcriticalIndex_ != 0)
        {
            externalSourcePowerRef_ = subcriticalIndex_ * fissionPower_;
            if (restart_)
            {
                reactorState_.readIfPresent
                (
                    "externalSourcePowerRef",
                    externalSourcePowerRef_,
                    keyType::LITERAL
                );
            }
            externalSourcePower_ =
                externalSourcePowerRef_*externalSourceModulation_;

            //  Beam parameters
            setBeamParameters();

            Info << "Beam initial parameters\n"
            << "    " << externalSourceBeamPower_ << " W\n"
            << "    " << externalSourceBeamIntensity_*1.602176634e-19 << " A"
            << endl;
        }


    }

    //  Compute total effective delayed neutron fraction
    forAll(betas_, i)
    {
        beta_ += betas_[i];
    }

    //  isFuel_ is set at the top of the constructor body (see above) since
    //  setInitOneGroupFlux() needs it before this point.
    //
    setCellField
    (
        fuelFeedbackCellField_,
        "fuelFeedbackZones"
    );
    setCellField
    (
        coolFeedbackCellField_,
        "coolFeedbackZones"
    );
    setCellField
    (
        structFeedbackCellField_,
        "structFeedbackZones"
    );
    setCellField
    (
        structMechFeedbackCellField_,
        "structMechFeedbackZones"
    );
    setCellField
    (
        drivelineFeedbackCellField_,
        "drivelineFeedbackZones"
    );

    //- Populate per-precursor pseudo time stepping parameters
    {
        int defaultSteps =
            nuclearData_.lookupOrDefault<int>("pseudoTimeSteps", 0);
        scalar defaultDt =
            nuclearData_.lookupOrDefault<scalar>("pseudoTimeStepSize", 1.0);
        scalar defaultRelax =
            nuclearData_.lookupOrDefault<scalar>("pseudoTimeRelaxation", 1.0);

        pseudoTimeSteps_.setSize(delayedGroups_);
        pseudoTimeStepSizes_.setSize(delayedGroups_);
        pseudoTimeRelaxations_.setSize(delayedGroups_);

        if (nuclearData_.found("pseudoTimeStepsList"))
        {
            labelList tmp = nuclearData_.lookupOrDefault<labelList>("pseudoTimeStepsList", labelList(delayedGroups_, defaultSteps));
            for (int i = 0; i < delayedGroups_; i++)
            {
                pseudoTimeSteps_[i] = (i < tmp.size() ? tmp[i] : defaultSteps);
            }
        }
        else
        {
            for (int i = 0; i < delayedGroups_; i++)
            {
                pseudoTimeSteps_[i] = defaultSteps;
            }
        }

        if (nuclearData_.found("pseudoTimeStepSizeList"))
        {
            scalarList tmp = nuclearData_.lookupOrDefault<scalarList>("pseudoTimeStepSizeList", scalarList(delayedGroups_, defaultDt));
            for (int i = 0; i < delayedGroups_; i++)
            {
                pseudoTimeStepSizes_[i] = (i < tmp.size() ? tmp[i] : defaultDt);
            }
        }
        else
        {
            for (int i = 0; i < delayedGroups_; i++)
            {
                pseudoTimeStepSizes_[i] = defaultDt;
            }
        }

        if (nuclearData_.found("pseudoTimeRelaxationList"))
        {
            scalarList tmp = nuclearData_.lookupOrDefault<scalarList>("pseudoTimeRelaxationList", scalarList(delayedGroups_, defaultRelax));
            for (int i = 0; i < delayedGroups_; i++)
            {
                pseudoTimeRelaxations_[i] = (i < tmp.size() ? tmp[i] : defaultRelax);
            }
        }
        else
        {
            for (int i = 0; i < delayedGroups_; i++)
            {
                pseudoTimeRelaxations_[i] = defaultRelax;
            }
        }
    }

    //  Set flag in base class dict so it can be accessed by the GeN-Foam main
    bool GEMReactivityBool(GEMReactivityMap_.size() > 1);
    this->IOdictionary::set("GEM", GEMReactivityBool);

    if (GEMReactivityBool)
    {
        GEMSodiumLevelRef_ = nuclearData_.get<scalar>("GEMSodiumLevelRef");

        //  Check that GEMReactivityMap is indexed by descending sodium level
        //  values
        for (int i = 0; i < GEMReactivityMap_.size()-1; i++)
        {
            Pair<scalar> X0(GEMReactivityMap_[i]);
            Pair<scalar> X1(GEMReactivityMap_[i+1]);
            if (X0.first() <= X1.first())
            {
                FatalErrorInFunction
                << "GEMReactivityMap should be indexed by descending sodium "
                << "level values!" << exit(FatalError);
            }
        }
    }


    //  Some notes on modelling choices, for clarity
    Info<< "The pointKinetics neutronics model currently computes average "
        << "perturbed values for feedback fields (T fuel, cladding, etc.) "
        << "by weighting those over oneGroupFlux. This is not technically "
        << "correct as they should be weighted also via the adjoint flux."
        << "This will be addressed in future updates, but given that the "
        << "adjoint flux is equal to the flux if dealing with only one energy "
        << "group, this is deemed fine for now." << endl;

    //  Report the restart state read from reactorState (setRestartState)
    if (restart_)
    {
        DynamicList<word> restored;
        for
        (
            const word key :
            {
                "fissionPower", "powerTarget", "externalSourcePowerRef",
                "externalSourceModulation", "powerRecord", "GEMReferenceFlow"
            }
        )
        {
            if (reactorState_.found(key, keyType::LITERAL))
            {
                restored.append(key);
            }
        }
        Info<< "pointKinetics: restart state read from reactorState: "
            << flatOutput(restored) << endl;
    }
}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::pointKineticNeutronics::setInitOneGroupFlux()
{
    initOneGroupFlux_ = oneGroupFlux_;
    normaliseInitOneGroupFlux();
}

void Foam::solvers::pointKineticNeutronics::normaliseInitOneGroupFlux()
{
    initOneGroupFluxN_ =
        initOneGroupFlux_/fvc::domainIntegrate(initOneGroupFlux_);
    //  Weight normalisation consistent with a precursor source restricted to the fuel zones
    domainIntegratedInitOneGroupFluxN_ =
        fvc::domainIntegrate(isFuel_*sqr(initOneGroupFluxN_)).value();
}

void Foam::solvers::pointKineticNeutronics::setCellField
(
    volScalarField& feedbackCellField,
    const word& keyword
)
{
    wordList feedbackZones
    (
        nuclearData_.lookupOrDefault(keyword, wordList())
    );
    if (feedbackZones.size() == 0)
    {
        forAll(feedbackCellField, i)
        {
            feedbackCellField[i] = 1.0;
        }
    }
    else
    {
        forAll(feedbackZones, i)
        {
            word zoneName(feedbackZones[i]);
            labelList zoneCells(mesh_.cellZones()[zoneName]);
            forAll(zoneCells, j)
            {
                label celli(zoneCells[j]);
                feedbackCellField[celli] = 1.0;
            }
        }
    }
}

void Foam::solvers::pointKineticNeutronics::setBeamParameters()
{
    if (intrinsicGain_ > 0)
    {
        externalSourceBeamPower_ = externalSourcePower_/intrinsicGain_;
        externalSourceBeamIntensity_ = externalSourceBeamPower_/beamEnergy_;
    }
}

Foam::scalar Foam::solvers::pointKineticNeutronics::calcDrivelineReactivity
(
    const scalar& drivelineExpansion
)
{
    scalar drivelineReactivity(0);

    label N(controlRodReactivityMap_.size());
    if (N > 1)
    {
        scalar xFirst(controlRodReactivityMap_[0].first());
        scalar xLast(controlRodReactivityMap_[N-1].first());

        //  If the map is indexed for ascending parameter values
        if (xFirst > xLast)
        {
            for (int i = 0; i < N-1; i++)
            {
                Pair<scalar> p0(controlRodReactivityMap_[i]);
                Pair<scalar> p1(controlRodReactivityMap_[i+1]);
                const scalar& x0(p0.first());
                const scalar& x1(p1.first());
                const scalar& y0(p0.second());
                const scalar& y1(p1.second());
                if
                (
                    drivelineExpansion <= x0
                and drivelineExpansion > x1
                )
                {
                    scalar m((y1-y0)/(x1-x0));
                    drivelineReactivity = m*(drivelineExpansion-x0) + y0;
                    break;
                }
            }
        }

        //  If the map is indexed for descending parameter values
        else
        {
            for (int i = 0; i < N-1; i++)
            {
                Pair<scalar> p0(controlRodReactivityMap_[i]);
                Pair<scalar> p1(controlRodReactivityMap_[i+1]);
                const scalar& x0(p0.first());
                const scalar& x1(p1.first());
                const scalar& y0(p0.second());
                const scalar& y1(p1.second());
                if
                (
                    drivelineExpansion > x0
                and drivelineExpansion <= x1
                )
                {
                    scalar m((y1-y0)/(x1-x0));
                    drivelineReactivity = m*(drivelineExpansion-x0) + y0;
                    break;
                }
            }
        }
    }

    return drivelineReactivity;
}


Foam::scalar Foam::solvers::pointKineticNeutronics::GEMZoneFlow() const
{
    const surfaceScalarField& phi(*phiOrig_);

    scalar flow(0);
    forAll(phiFaces_, i)
    {
        const label patchi(phiPatches_[i]);
        flow +=
        (
            patchi < 0
          ? phi[phiFaces_[i]]
          : phi.boundaryField()[patchi][phiFaces_[i]]
        )*phiMagSf_[i];
    }

    return returnReduce(flow, sumOp<scalar>());
}


// For now GEM REACTIVTY does NOT work in GeN-Foam 2.0
Foam::Pair<Foam::scalar>
Foam::solvers::pointKineticNeutronics::calcGEMLevelAndReactivity()
{
    scalar GEMSodiumLevel(0);
    scalar GEMReactivity(0);



    if (this->get<bool>("GEM"))
    {

        if(phiOrig_ == nullptr)
        {
            word regionName(this->getOrDefault<word>("fluidRegionName", "fluidRegion"));

            //For now hard-coding the fluid mesh to be named fluidRegion
            const fvMesh& THMesh(mesh_.time().lookupObjectRef<fvMesh>(regionName));
            phiOrig_ = THMesh.findObject<surfaceScalarField>("phi");

            //  The faces of the zone, in the zone orientation (flipMap). An
            //  internal face takes phi of the face, a boundary face the value
            //  of its patch, and faces on empty patches carry no flux. A face
            //  on a processor patch belongs to the zone on both processors: it
            //  is counted once, on the owner side. decomposePar flips the
            //  flipMap entry of every face it turns, so the sum is the same as
            //  in serial
            const faceZone& zone
            (
                THMesh.faceZones()[nuclearData_.get<word>("GEMFlowFaceZone")]
            );
            const boolList& flip(zone.flipMap());
            const polyBoundaryMesh& patches(THMesh.boundaryMesh());
            const scalarField magSf(mag(THMesh.faceAreas()));

            DynamicList<label> faces(zone.size());
            DynamicList<label> facePatches(zone.size());
            DynamicList<scalar> faceMagSf(zone.size());
            forAll(zone, i)
            {
                const label facei(zone[i]);
                label patchi(-1);
                label patchFacei(facei);

                if (!THMesh.isInternalFace(facei))
                {
                    patchi = patches.whichPatch(facei);
                    const polyPatch& pp(patches[patchi]);
                    if
                    (
                        isA<emptyPolyPatch>(pp)
                     || (
                            isA<processorPolyPatch>(pp)
                         && !refCast<const processorPolyPatch>(pp).owner()
                        )
                    )
                    {
                        continue;
                    }
                    patchFacei = facei - pp.start();
                }

                faces.append(patchFacei);
                facePatches.append(patchi);
                faceMagSf.append(flip[i] ? -magSf[facei] : magSf[facei]);
            }
            phiFaces_.transfer(faces);
            phiPatches_.transfer(facePatches);
            phiMagSf_.transfer(faceMagSf);

            //  The reference flow is the one at the start of the transient:
            //  on a restart it was read from reactorState
            if (!intPhiRefRestored_)
            {
                intPhiRef_ = GEMZoneFlow();
            }
        }

        const scalar intPhiFrac(GEMZoneFlow()/intPhiRef_);

        //  Specific FFTF relationship between flow fraction and GEM sodium
        //  level
        GEMSodiumLevel =
            (265.0-539504/(2440.13+sqr(intPhiFrac*100)))/100
        -   GEMSodiumLevelRef_;

        Info << "Level is " << GEMSodiumLevel<<endl;

        label N(GEMReactivityMap_.size()-1);
        if (GEMReactivityMap_.size() > 1)
        {
            if (GEMSodiumLevel >= GEMReactivityMap_[0].first())
            {
                GEMReactivity = GEMReactivityMap_[0].second();
            }
            else if (GEMSodiumLevel <= GEMReactivityMap_[N].first())
            {
                GEMReactivity = GEMReactivityMap_[N].second();
            }
            else
            {
                for (int i = 0; i < GEMReactivityMap_.size()-1; i++)
                {
                    Pair<scalar> X0(GEMReactivityMap_[i]);
                    Pair<scalar> X1(GEMReactivityMap_[i+1]);
                    if
                    (
                        GEMSodiumLevel <= X0.first()
                    and GEMSodiumLevel > X1.first()
                    )
                    {
                        scalar m
                        (
                            (X1.second()-X0.second())/(X1.first()-X0.first())
                        );
                        GEMReactivity =
                            m*(GEMSodiumLevel-X0.first()) + X0.second();

                        Info <<"Reactivity finally is " << GEMReactivity<<endl;
                        break;
                    }
                }
            }
        }
    }

    return Pair<scalar>(GEMSodiumLevel, GEMReactivity);
}


void Foam::solvers::pointKineticNeutronics::setRestartState()
{
    //  All read back by the constructor on a restart (power is also the
    //  target power of the eigenvalue solvers)
    reactorState_.set("power", power_);

    //  Read back instead of recomputed as power - decay power (round-off);
    //  its presence also marks reactorState as a restart state
    reactorState_.set("fissionPower", fissionPower_);

    if (!liquidFuel_)
    {
        reactorState_.set("precursorPowers", precursorPowers_);
    }

    if (externalSourceNeutronics_)
    {
        reactorState_.set("powerTarget", powerTarget_);
        reactorState_.set("externalSourcePowerRef", externalSourcePowerRef_);
        reactorState_.set
        (
            "externalSourceModulation",
            externalSourceModulation_
        );

        //  Bounded: the solve drops the entries that no later look-up uses
        if (externalSourceMode_ == "powerMonitoring")
        {
            reactorState_.set("powerRecord", powerRecordPtr_);
        }
    }

    //  GEM reference flow, established at the first solve of the transient
    if (phiOrig_ != nullptr)
    {
        reactorState_.set("GEMReferenceFlow", intPhiRef_);
    }
}


void Foam::solvers::pointKineticNeutronics::correctPhysics()
{
    pTotOld_ = power_;

    if (!liquidFuel_)
    {
        solveSolidFuel();
    }
    else
    {
        solveLiquidFuel();
    }
}

// ************************************************************************* //
