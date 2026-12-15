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

#include "SNNeutronics.H"
#include "addToRunTimeSelectionTable.H"
#include "fvm.H"
#include "fvMatrices.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(SNNeutronics, 0);

    addToRunTimeSelectionTable
    (
        solver,
        SNNeutronics,
        dynamicFvMesh
    );
}
}

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::solvers::spatialNeutronics::fieldOptions
Foam::solvers::SNNeutronics::SNFields()
{
    fieldOptions opts;
    opts.sourceWrite = IOobject::AUTO_WRITE;
    opts.fluxStar = false;
    opts.scatteringSourceExtra = false;
    opts.albedo = false;

    return opts;
}


void Foam::solvers::SNNeutronics::updateScalarFlux(const label energyI)
{
    const scalarField& weights = quadrature_.weights();

    flux_[energyI] *= 0.0;
    forAll(angularFlux_[energyI], directionI)
    {
        flux_[energyI] +=
            angularFlux_[energyI][directionI] * weights[directionI];
    }
}


void Foam::solvers::SNNeutronics::updateFacePhis()
{
    forAll(facePhis_, directionI)
    {
        facePhis_[directionI] =
            quadrature_.directions()[directionI] & mesh_.Sf();
    }
}


void Foam::solvers::SNNeutronics::readControls
(
    const dictionary& neutronTransport
)
{
    aitkenAccelerationEigenvalue_ =
        neutronTransport.getOrDefault("aitkenAccelerationEigenvalue", false);

    innToOutTolerance_ =
        neutronTransport.getOrDefault<scalar>("innToOutTolerance", 0.01);

    maxInnerIter_ = neutronTransport.getOrDefault<label>("maxInnerIter", 3);
}


void Foam::solvers::SNNeutronics::updateFluxes()
{
    forAll(flux_, energyI)
    {
        updateScalarFlux(energyI);
    }
}


void Foam::solvers::SNNeutronics::normalise(const scalar pTot)
{
    forAll(flux_, energyI)
    {
        flux_[energyI] *= pTarget_ / pTot;
        forAll(angularFlux_[energyI], directionI)
        {
            angularFlux_[energyI][directionI] *= pTarget_ / pTot;
        }
    }
}


void Foam::solvers::SNNeutronics::beforeIterations()
{
    // keff extrapolated from those of the last calls, before the precursor
    // solve that uses it
    if (aitkenAccelerationEigenvalue_)
    {
        aitkenAccelerationEigenvalue();
    }

    // In eigenvalue mode, the scalar fluxes of the normalised angular
    // fluxes: normalise() scales both, and the weighted sum of the scaled
    // angular fluxes rounds differently from the scaled scalar flux
    if (eigenvalueNeutronics_)
    {
        updateFluxes();
    }

    // Liquid-fuel transport, fission source, precursors and delayed source
    // (SN reads no predictor flags, so no predictor runs)
    spatialNeutronics::beforeIterations();
}


void Foam::solvers::SNNeutronics::solveGroups(scalar& neutroResidual)
{
    const PtrList<volScalarField>& IV = xs_.IV();
    const PtrList<volScalarField>& sigmaRemoval = xs_.sigmaRemoval();
    const PtrList<volScalarField>& chiDelayed = xs_.chiDelayed();
    const PtrList<volScalarField>& chiPrompt = xs_.chiPrompt();
    const volScalarField& BetaTot = xs_.BetaTot();
    const volScalarField& delayedSource = delayedNeutroSource();
    const volScalarField& fissionSource = neutroSource();

    // The equations have a time derivative in transient mode only: in
    // eigenvalue mode no old-time level of the angular fluxes is stored
    const bool transient = !eigenvalueNeutronics_;

    neutroResidual = 0.0;

    forAll(flux_, energyI)
    {
        // Transient mode: the prompt fission of the current fluxes in the
        // sources of scatteringSource_, that of the group itself updated in
        // the inner iterations. Eigenvalue mode: the fission source of the
        // start of the call (beforeIterations()), as in diffusion and SP3,
        // so that each call is one power iteration. With the prompt fission
        // of the group in the inner iterations and keff from the power
        // ratio, a one-group eigenvalue problem does not converge (the
        // converged inner problem gives k_new = beta k_inf/(1 - (1 - beta)
        // k_inf/k), slope -(1 - beta)/beta at k_inf)
        scatteringSource_.prepareGroup(energyI, keff_, transient);
        scalar innerResidual = 0.0;
        label innerIter = 0;

        // Terms that are the same for all directions of the group, built
        // once: time coefficient (transient mode), total cross section
        // (removal and in-group scattering) and delayed source, plus the
        // prompt fission source in eigenvalue mode. The time
        // coefficient keeps the name of the expression it replaces, which
        // forms the ddt scheme key; the other two are the Sp coefficient and
        // a source. They are used through const references: an operator
        // applied to a tmp itself would reuse (overwrite) its field
        const tmp<volScalarField> ttimeCoeff
        (
            transient
          ? (1-eigenvalueNeutronics_)*IV[energyI]
          : tmp<volScalarField>()
        );
        const tmp<volScalarField> tsigmaTotal
        (
            sigmaRemoval[energyI] + scatteringSource_.selfScattering()
        );
        const tmp<volScalarField> tgroupDelayedSource
        (
            transient
          ? delayedSource * chiDelayed[energyI]
          : delayedSource * chiDelayed[energyI]
          + fissionSource*(1 - BetaTot)*chiPrompt[energyI]/keff_
        );
        const volScalarField& sigmaTotal = tsigmaTotal();
        const volScalarField& groupDelayedSource = tgroupDelayedSource();

        do
        {
            innerResidual = 0.0;
            forAll(angularFlux_[energyI], directionI)
            {
                volScalarField& psi = angularFlux_[energyI][directionI];

                scatteringSource_.updateIntraSource(directionI);
                facePhi_ = facePhis_[directionI];

                // Streaming, after the time derivative in transient mode
                const tmp<fvMatrix<scalar>> tstreaming
                (
                    transient
                  ? fvm::ddt(ttimeCoeff(), psi)
                  + fvm::div(facePhi_, psi, "div(facePhi_,angularFlux_)")
                  : fvm::div(facePhi_, psi, "div(facePhi_,angularFlux_)")
                );

                scalar localResidual = solve
                (
                    tstreaming
                  + fvm::Sp(sigmaTotal, psi)
                ==
                    scatteringSource_.extraSource(directionI)
                  + scatteringSource_.intraSource(directionI)
                  + groupDelayedSource
                ).max().initialResidual();

                innerResidual = max(innerResidual, localResidual);
                neutroResidual = max(neutroResidual, localResidual);
            }

            updateScalarFlux(energyI);
            innerIter++;
        }
        while
        (
            (innerResidual > (neutroResidual*innToOutTolerance_))
         && (innerIter < maxInnerIter_)
        );

        scatteringSource_.clear();
    }

    // In transient mode the fission source of the scalar fluxes of this
    // iteration (those of the last inner sweep of each group), for the
    // precursor solve that follows it (precursorsInIterations()); in
    // eigenvalue mode it stays that of beforeIterations()
    if (!eigenvalueNeutronics_)
    {
        updateFissionSource();
    }
}


void Foam::solvers::SNNeutronics::aitkenAccelerationEigenvalue()
{
    #include "aitkenAccelerationEigenvalue.H"
}


Foam::word Foam::solvers::SNNeutronics::angularFluxName
(
    const label energyI,
    const label directionI
)
{
    // No name may end in "_<digits>": OpenFOAM names the old time of a field
    // <name>_0 and stores no old time for a field so named
    return
        "angularFlux_" + Foam::name(energyI) + "_d" + Foam::name(directionI);
}


void Foam::solvers::SNNeutronics::checkAngularFluxNames() const
{
    // Whether the start time has a field file of this name, as
    // READ_IF_PRESENT would read it
    const auto hasFile = [this](const word& fieldName)
    {
        return
            IOobject
            (
                fieldName,
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            ).typeHeaderOk<volScalarField>(true);
    };

    const label nDirections = quadrature_.size();

    // First file with a name of earlier versions, "angularFlux_<g>_<d>",
    // with d the index of the direction in the eight octants
    word oldName;
    for (label energyI = 0; energyI < xs_.energyGroups(); ++energyI)
    {
        for (label directionI = 0; directionI < nDirections; ++directionI)
        {
            const word name
            (
                "angularFlux_" + Foam::name(energyI)
              + "_" + Foam::name(quadrature_.fullSetIndex(directionI))
            );

            if (oldName.empty() && hasFile(name))
            {
                oldName = name;
            }
        }
    }

    if (!returnReduceOr(!oldName.empty()))
    {
        return;
    }

    bool newFound = false;
    for (label energyI = 0; energyI < xs_.energyGroups(); ++energyI)
    {
        for (label directionI = 0; directionI < nDirections; ++directionI)
        {
            newFound =
                newFound
             || hasFile
                (
                    angularFluxName
                    (
                        energyI,
                        quadrature_.fullSetIndex(directionI)
                    )
                );
        }
    }

    if (!returnReduceOr(newFound))
    {
        FatalErrorInFunction
            << "The start time " << mesh_.time().timeName() << " of region "
            << mesh_.name() << " has angular-flux files with the names of"
            << " earlier versions, angularFlux_<g>_<d>";

        if (!oldName.empty())
        {
            FatalError<< " (" << oldName << ")";
        }

        FatalError
            << ", and none with the names angularFlux_<g>_d<d> of this"
            << " version (angularFlux_0_d0, angularFlux_0_d1, ...). The"
            << " angular fluxes were renamed because OpenFOAM stores no old"
            << " time for a field whose name ends in _0, so direction 0 had"
            << " a wrong time derivative in transients. Rename the files of"
            << " the start time"
            << " (in every processor directory of a decomposed case),"
            << " angularFlux_<g>_<d> to angularFlux_<g>_d<d>"
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::SNNeutronics::SNNeutronics
(
    dynamicFvMesh& mesh
)
:
    spatialNeutronics(mesh, SNFields()),
    quadrature_(mesh, xs_.legendreMoments()),
    facePhi_("facePhi", vector(1, 0, 0) & mesh_.Sf()),
    facePhis_(quadrature_.size()),
    angularFlux_(xs_.energyGroups()),
    scatteringSource_(xs_, quadrature_, flux_, angularFlux_),
    keff0_(0.0),
    keff1_(0.0),
    keff2_(0.0),
    aitkenIterCounter_(0),
    aitkenIterNo_(0)
{
    warnExternalSourceIgnored();
    checkAngularFluxNames();

    // oneGroupFlux_ keeps its read value until the first call: unlike the
    // other spatial solvers, SN does not sum the fluxes here

    forAll(angularFlux_, energyI)
    {
        angularFlux_[energyI].setSize(quadrature_.size());
        forAll(angularFlux_[energyI], directionI)
        {
            angularFlux_[energyI].set
            (
                directionI,
                new volScalarField
                (
                    IOobject
                    (
                        angularFluxName
                        (
                            energyI,
                            quadrature_.fullSetIndex(directionI)
                        ),
                        mesh_.time().timeName(),
                        mesh_,
                        IOobject::READ_IF_PRESENT,
                        IOobject::AUTO_WRITE
                    ),
                    defaultFlux_
                )
            );
        }
    }

    // Omega_d . S_f of every direction, not registered: nothing looks
    // these fields up
    forAll(facePhis_, directionI)
    {
        facePhis_.set
        (
            directionI,
            new surfaceScalarField
            (
                IOobject
                (
                    word::null,
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    IOobject::NO_REGISTER
                ),
                quadrature_.directions()[directionI] & mesh_.Sf()
            )
        );
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::SNNeutronics::deformMesh()
{
    spatialNeutronics::deformMesh();

    // The face fluxes built by the constructor belong to the mesh read at
    // the start of the run; after a move the streaming term needs the faces
    // of the moved mesh, consistent with its cell volumes
    if (mesh_.moving())
    {
        updateFacePhis();
    }
}


// ************************************************************************* //
