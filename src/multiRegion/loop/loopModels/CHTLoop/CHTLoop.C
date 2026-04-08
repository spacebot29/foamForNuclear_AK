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

#include "CHTLoop.H"
#include "zeroGradientFvPatchFields.H"
#include "mergeOrSplitBaffles.H"
#include "fvmSup.H"
#include "fixedValuePointPatchFields.H"
#include "primitivePatchInterpolation.H"
#include "mappedPatchBase.H"
#include "mixedFvPatchField.H"



// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(CHTLoop, 0);
    addToRunTimeSelectionTable(loop, CHTLoop, Time);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::CHTLoop::CHTLoop
(
    const word& name,
    const Time& runTime
)
:
    loop(name, runTime)
{}


// * * * * * * * * * * * * * * * * * Member Functions * * * * * * * * * * * * * * * //

void Foam::solvers::CHTLoop::readConfig(const dictionary& loopDict)
{
    CHTProperties_     = loopDict.subDict("CHTLoopCoeffs");
    fluidRegionName_   = CHTProperties_.get<word>("fluidRegionName");
    solidRegionName_   = CHTProperties_.get<word>("solidRegionName");
    couplingStartTime_ = CHTProperties_.getOrDefault<scalar>("couplingStartTime", 0);
    maxResidual_       = loopDict.get<scalar>("maxResidual");
    maxIterations_     = loopDict.get<label>("maxIterations");
    useHTC_            = CHTProperties_.getOrDefault<bool>("useHTC", false);
    oneWayCoupling_    = CHTProperties_.getOrDefault<bool>("oneWayCoupling", false);
    fluidKappa_        = CHTProperties_.getOrDefault<word>("fluidKappa", "kappaEff");
    solidKappa_        = CHTProperties_.getOrDefault<word>("solidKappa", "k");

    // Identify fluid and solid child indices by blockName()
    if (children_.size() != 2)
    {
        FatalErrorInFunction
            << "CHTLoop requires exactly one fluid and one solid child"
            << exit(FatalError);
    }

    forAll(children_, i)
    {
        if (children_[i].blockName() == fluidRegionName_)
            fluidSolverID_ = i;
        else if (children_[i].blockName() == solidRegionName_)
            solidSolverID_ = i;
    }

    // Resolve patch indices
    wordList fluidPatches = CHTProperties_.get<wordList>("fluidPatches");
    wordList solidPatches = CHTProperties_.get<wordList>("solidPatches");

    if (fluidPatches.size() != solidPatches.size())
    {
        FatalErrorInFunction
            << "Number of fluidPatches and solidPatches must be equal"
            << exit(FatalError);
    }

    fluidPatchIDs_.setSize(fluidPatches.size());
    solidPatchIDs_.setSize(solidPatches.size());

    forAll(fluidPatches, i)
    {
        fluidPatchIDs_[i] =
            meshHandler_->returnMesh(fluidRegionName_)
                .boundaryMesh().findPatchID(fluidPatches[i]);

        if (fluidPatchIDs_[i] == -1)
            FatalErrorInFunction
                << "Patch " << fluidPatches[i]
                << " not found in fluid region " << fluidRegionName_
                << exit(FatalError);

        solidPatchIDs_[i] =
            meshHandler_->returnMesh(solidRegionName_)
                .boundaryMesh().findPatchID(solidPatches[i]);

        if (solidPatchIDs_[i] == -1)
            FatalErrorInFunction
                << "Patch " << solidPatches[i]
                << " not found in solid region " << solidRegionName_
                << exit(FatalError);
    }
}

void Foam::solvers::CHTLoop::correctPhysics()
{
    const bool coupled = runTime_.value() > couplingStartTime_;

    if (oneWayCoupling_)
    {
        word targetRegion = CHTProperties_.get<word>("targetRegion");
        if (targetRegion == fluidRegionName_)
        {
            children_[solidSolverID_].execute();
            if (coupled) fromSolidToFluid();
            children_[fluidSolverID_].execute();
        }
        else if (targetRegion == solidRegionName_)
        {
            children_[fluidSolverID_].execute();
            if (coupled) fromFluidToSolid();
            children_[solidSolverID_].execute();
        }
        else
        {
            FatalErrorInFunction
                << "targetRegion must be either "
                << fluidRegionName_ << " or " << solidRegionName_
                << exit(FatalError);
        }
    }
    else
    {
        scalar iterN(0);
        scalar residual(0);

        do
        {
            children_[fluidSolverID_].execute();
            if (coupled) fromFluidToSolid();

            children_[solidSolverID_].execute();
            if (coupled) fromSolidToFluid();

            residual = calcFSIResidual();
            ++iterN;

            if (residual < maxResidual_)
                Info<< nl
                    << "CHT loop " << loopName_
                    << " converged after " << iterN << " iterations"
                    << nl << endl;
        }
        while (residual > maxResidual_ && iterN < maxIterations_);
    }
}


void Foam::solvers::CHTLoop::fromFluidToSolid()
{
    dynamicFvMesh& solidMesh = const_cast<dynamicFvMesh&>
    (
        meshHandler_->returnMesh(solidRegionName_)
    );

    // Get patch and field

    const volScalarField& Ts = solidMesh.lookupObject<volScalarField>("T");

    forAll(solidPatchIDs_, solidPatchI)
    {
        const fvPatchScalarField& T_patch = Ts.boundaryField()[solidPatchIDs_[solidPatchI]];

        const mixedFvPatchField<scalar>& mixedPatch =
        refCast<const mixedFvPatchField<scalar>>(T_patch);

        scalarField& refVal = const_cast<scalarField&>(mixedPatch.refValue());
        scalarField& valueFrac = const_cast<scalarField&>(mixedPatch.valueFraction());
        scalarField& refGrad = const_cast<scalarField&>(mixedPatch.refGrad());


        int oldTag = UPstream::msgType();
        UPstream::msgType() = oldTag + 1;


        const mappedPatchBase& Tmpp = refCast<const mappedPatchBase>
        (
            mixedPatch.patch().patch()
        );

        const polyMesh& nbrMesh = Tmpp.sampleMesh();
        const fvPatch& nbrPatch = refCast<const fvMesh>
        (
            nbrMesh
        ).boundary()[Tmpp.samplePolyPatch().index()];

        scalarList temperatureFluid =
            nbrPatch.lookupPatchField<volScalarField, scalar>("T").patchInternalField();

        bool useHTC = CHTProperties_.get<bool>("useHTC");

        scalarList htcFluid =
        (
            useHTC
                ? nbrPatch.lookupPatchField<volScalarField, scalar>("htc")
                : nbrPatch.lookupPatchField<volScalarField, scalar>(fluidKappa_) * nbrPatch.deltaCoeffs()
        );

        scalarField solidWeight =
        (
            solidMesh.boundary()[solidPatchIDs_[solidPatchI]].lookupPatchField<volScalarField, scalar>(solidKappa_)
            * solidMesh.boundary()[solidPatchIDs_[solidPatchI]].deltaCoeffs()
        );

        // Set ref value
        Tmpp.distribute(temperatureFluid);
        refVal = temperatureFluid;

        // Set value fraction
        Tmpp.distribute(htcFluid);
        valueFrac = htcFluid / (solidWeight + htcFluid);

        // Set gradient
        refGrad = 0;
    }
}

void Foam::solvers::CHTLoop::fromSolidToFluid()
{
    dynamicFvMesh& fluidMesh = const_cast<dynamicFvMesh&>
    (
        meshHandler_->returnMesh(fluidRegionName_)
    );

    const volScalarField& Tf = fluidMesh.lookupObject<volScalarField>("T");

    forAll(fluidPatchIDs_, fluidPatchI)
    {
        const fvPatchScalarField& T_patch = Tf.boundaryField()[fluidPatchIDs_[fluidPatchI]];

        const mixedFvPatchField<scalar>& mixedPatch =
        refCast<const mixedFvPatchField<scalar>>(T_patch);

        scalarField& refVal = const_cast<scalarField&>(mixedPatch.refValue());
        scalarField& valueFrac = const_cast<scalarField&>(mixedPatch.valueFraction());
        scalarField& refGrad = const_cast<scalarField&>(mixedPatch.refGrad());


        int oldTag = UPstream::msgType();
        UPstream::msgType() = oldTag+1;


        const mappedPatchBase& Tmpp = refCast<const mappedPatchBase>
        (
            mixedPatch.patch().patch()
        );

        const polyMesh& nbrMesh = Tmpp.sampleMesh();
        const fvPatch& nbrPatch = refCast<const fvMesh>
        (
            nbrMesh
        ).boundary()[Tmpp.samplePolyPatch().index()];

        scalarList temperatureSolid =
            nbrPatch.lookupPatchField<volScalarField, scalar>("T").patchInternalField();

        scalarList htcSolid =
            nbrPatch.lookupPatchField<volScalarField, scalar>(solidKappa_) * nbrPatch.deltaCoeffs();

        bool useHTC(CHTProperties_.get<bool>("useHTC"));
        scalarField fluidWeight =
        (
            useHTC
                ? (fluidMesh.boundary()[fluidPatchIDs_[fluidPatchI]].lookupPatchField<volScalarField, scalar>("htc"))
                : (fluidMesh.boundary()[fluidPatchIDs_[fluidPatchI]].lookupPatchField<volScalarField, scalar>(fluidKappa_)
                    * fluidMesh.boundary()[fluidPatchIDs_[fluidPatchI]].deltaCoeffs())
        );

        // Set ref value
        Tmpp.distribute(temperatureSolid);
        refVal = temperatureSolid;

        // Set value fraction
        Tmpp.distribute(htcSolid);
        valueFrac = htcSolid / (fluidWeight + htcSolid);

        // Set gradient
        refGrad = 0;
    }
}

Foam::scalar Foam::solvers::CHTLoop::calcFSIResidual()
{
    scalar maxResidual(0);

    dynamicFvMesh& solidMesh = const_cast<dynamicFvMesh&>
    (
        meshHandler_->returnMesh(solidRegionName_)
    );

    const volScalarField& Ts =
        solidMesh.lookupObject<volScalarField>("T");

    forAll(solidPatchIDs_, solidPatchI)
    {
        const label patchID = solidPatchIDs_[solidPatchI];

        const fvPatchScalarField& TsPatch =
            Ts.boundaryField()[patchID];

        const mixedFvPatchField<scalar>& mixedPatch =
            refCast<const mixedFvPatchField<scalar>>(TsPatch);

        const mappedPatchBase& Tmpp =
            refCast<const mappedPatchBase>
            (
                mixedPatch.patch().patch()
            );

        const polyMesh& nbrMesh = Tmpp.sampleMesh();

        const fvPatch& nbrPatch =
            refCast<const fvMesh>(nbrMesh)
                .boundary()[Tmpp.samplePolyPatch().index()];

        // --- 1. Fluid temperature at fluid patch (internal field)

        scalarList Tf = nbrPatch.lookupPatchField<volScalarField, scalar>("T");

        // --- 2. Map fluid → solid

        Tmpp.distribute(Tf);   // now Tf lives on solid patch addressing

        // --- 3. Solid patch temperature (boundary field)

        const scalarField& TsSolid = TsPatch;

        // --- 4. Residual on the interface

        scalarField residual(Tf - TsSolid);

        // --- 5. L2 norm of residual

        scalar residualNorm =
            Foam::sqrt(gSum(magSqr(residual)));

        Info<< "Thermal residual norm on solid patch "
            << mixedPatch.patch().name() << " : " << residualNorm << endl;

        maxResidual = max(maxResidual, residualNorm);
    }

    return maxResidual;
}


// ************************************************************************* //
