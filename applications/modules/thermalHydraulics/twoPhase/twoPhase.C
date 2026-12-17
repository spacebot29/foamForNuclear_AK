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

#include "twoPhase.H"
#include "addToRunTimeSelectionTable.H"
#include "processorFvPatch.H"
#include "cyclicFvPatch.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(twoPhase, 0);
    addToRunTimeSelectionTable
    (
        solver,
        twoPhase,
        dynamicFvMesh
    );
}
}

const Foam::Enum
<
    Foam::solvers::twoPhase::alphaEqnsSolver
>
Foam::solvers::twoPhase::alphaEqnsSolverNames_
(
    {
        {
            alphaEqnsSolver::MULES,
            "MULES"
        },
        {
            alphaEqnsSolver::implicitUpwind,
            "implicitUpwind"
        }
    }
);

const Foam::Enum
<
    Foam::solvers::twoPhase::partialEliminationMode
>
Foam::solvers::twoPhase::partialEliminationModeNames_
(
    {
        {
            partialEliminationMode::none,
            "none"
        },
        {
            partialEliminationMode::legacy,
            "explicit"
        },
        {
            partialEliminationMode::implicit,
            "implicit"
        }
    }
);

const Foam::Enum
<
    Foam::solvers::twoPhase::contErrCompensationMode
>
Foam::solvers::twoPhase::contErrCompensationModeNames_
(
    {
        {
            contErrCompensationMode::none,
            "none"
        },
        {
            contErrCompensationMode::Su,
            "Su"
        },
        {
            contErrCompensationMode::Sp,
            "Sp"
        },
        {
            contErrCompensationMode::SuSp,
            "SuSp"
        }
    }
);

const Foam::Enum
<
    Foam::solvers::twoPhase::heStabilizationMode
>
Foam::solvers::twoPhase::heStabilizationModeNames_
(
    {
        {
            heStabilizationMode::cutoff,
            "cutoff"
        },
        {
            heStabilizationMode::source,
            "source"
        }
    }
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::twoPhase::twoPhase
(
    dynamicFvMesh& mesh
)
:
    thermalHydraulicsModel
    (
        mesh.time(),
        mesh,
        fv::options::New(mesh)
    ),
    //  The structure needs to be created before the fluids because
    //  the turbulence models created by the fluids might require a reference
    //  to the structure (obtained via objectRegistry lookup in the specific
    //  turbulence model class)
    structure_
    (
        this->subDict("structureProperties"),
        mesh,
        this->powerDensityNeutronics_
    ),
    fluid1_
    (
        this->subDict(this->get<word>("fluid1") + "Properties"),
        mesh,
        this->get<word>("fluid1"),
        this->powerDensityNeutronicsToLiquid_
    ),
    fluid2_
    (
        this->subDict(this->get<word>("fluid2") + "Properties"),
        mesh,
        this->get<word>("fluid2"),
        this->powerDensityNeutronicsToLiquid_
    ),
    movingAlpha_
    (
        "movingAlpha",
        1.0 - structure_
    ),
    FFPair_(fluid1_, fluid2_, *this),
    F1SPair_(fluid1_, structure_, *this),
    F2SPair_(fluid2_, structure_, *this),
    U_
    (
        IOobject
        (
            "U",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector("", dimVelocity, vector::zero)
    ),
    rho_
    (
        IOobject
        (
            "rho",  // <- Mixture density. It must be named "rho": some
                    // OpenFOAM classes used by the solver look up a field
                    // of this name
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("", dimDensity, 0.0)
    ),
    residual_(0),
    energyResidual_(0),
    bothPhasesArePresent_(false),
    withinMarginToPhaseChange_(false),
    alphaEqnsSolver_
    (
        alphaEqnsSolverNames_.get
        (
            mesh_.solverDict("alpha").get<word>("solver")
        )
    ),
    partialEliminationMode_
    (
        partialEliminationModeNames_.getOrDefault
        (
            "partialEliminationMode",
            pimple_.dict(),
            partialEliminationMode::none
        )
    ),
    UContErrCompensationMode_
    (
        contErrCompensationModeNames_.get
        (
            (pimple_.dict().found("UContinuityErrorCompensationMode")) ?
                pimple_.dict().get<word>
                (
                    "UContinuityErrorCompensationMode"
                ) :
                pimple_.dict().getOrDefault<word>
                (
                    "continuityErrorCompensationMode",
                    "SuSp"
                )
        )
    ),
    heContErrCompensationMode_
    (
        contErrCompensationModeNames_.get
        (
            (pimple_.dict().found("heContinuityErrorCompensationMode")) ?
                pimple_.dict().get<word>
                (
                    "heContinuityErrorCompensationMode"
                ) :
                pimple_.dict().getOrDefault<word>
                (
                    "continuityErrorCompensationMode",
                    "SuSp"
                )
        )
    ),
    heStabilizationMode_
    (
        heStabilizationModeNames_.get
        (
            pimple_.dict().getOrDefault<word>
            (
                "enthalpyStabilizationMode",
                "cutoff"
            )
        )
    ),
    heCutoff_
    (
        pimple_.dict().getOrDefault<scalar>("enthalpyCutoff", 100)
    ),
    oscillationLimiterFraction_
    (
        pimple_.dict().getOrDefault<scalar>
        (
            "oscillationLimiterFraction",
            0.0
        )
    )
{
    // Pipe junctions: the two-phase pressure equation does not give the two
    // sides of a discontinuousCyclicAMI junction the same flux, nor apply the
    // flux factor of conditionalCyclicAMI (see onePhase)
    forAll(mesh.boundary(), patchi)
    {
        if (mesh.boundary()[patchi].type() == "discontinuousCyclicAMI")
        {
            FatalErrorInFunction
                << "Patch " << mesh.boundary()[patchi].name() << " is a"
                << " discontinuousCyclicAMI pipe junction, which twoPhase does"
                << " not handle (the fluxes of the two sides would differ);"
                << " pipe junctions are handled by onePhase"
                << exit(FatalError);
        }
    }

    setRefCell
    (
        p_,
        p_rgh_,
        pimple_.dict(),
        pRefCell_,
        pRefValue_,
        forcePRef_
    );
    mesh.setFluxRequired(p_rgh_.name());
    //  Init autoPtr-managed fields, namely flowQuality, XLM (i.e.
    //  Lockhart-Martinelli parameter) and dispersion
    fluid1_.initTwoPhaseFields();
    fluid2_.initTwoPhaseFields();

    //  Construct twoPhaseDragFactor (needs to be done AFTER fluid twoPhase
    //  field init as some fields of the fluid class that can be required by
    //  some twoPhaseDragFactor sub-models are not initialized yet)
    if (this->subDict("physicsModels").found("twoPhaseDragMultiplierModel"))
    {
        if
        (
            this->subDict
            (
                "physicsModels"
            ).subDict
            (
                "twoPhaseDragMultiplierModel"
            ).toc().size() != 0
        )
        {
            twoPhaseDragFactorPtr_.reset
            (
                new twoPhaseDragFactor
                (
                    F1SPair_,
                    F2SPair_,
                    *this
                )
            );
        }
    }
    //  If only one of the two phase-fraction fields is found on disk (e.g.
    //  solvePhase set to the phase whose fields are provided), set the other
    //  to 1 minus it. A missing phase fraction defaults to 0, so a provided
    //  phase fraction that is also 0 everywhere would give 0/0 in the
    //  normalization below
    IOobject fluid1Header
    (
        "alpha."+fluid1_.name(),
        mesh_.time().timeName(),
        mesh_,
        IOobject::NO_READ
    );
    IOobject fluid2Header
    (
        "alpha."+fluid2_.name(),
        mesh_.time().timeName(),
        mesh_,
        IOobject::NO_READ
    );
    if
    (
        !fluid1Header.typeHeaderOk<volScalarField>(true)
    and fluid2Header.typeHeaderOk<volScalarField>(true)
    )
    {
        fluid1_.volScalarField::operator=(geometricOneField()-fluid2_);
    }
    if
    (
        !fluid2Header.typeHeaderOk<volScalarField>(true)
    and fluid1Header.typeHeaderOk<volScalarField>(true)
    )
    {
        fluid2_.volScalarField::operator=(geometricOneField()-fluid1_);
    }

    //  Normalize phase fraction fields, structure is left unchanged
    volScalarField corr(movingAlpha_/(fluid1_+fluid2_));
    fluid1_.volScalarField::operator*=(corr);
    fluid2_.volScalarField::operator*=(corr);
    fluid1_.correctBoundaryConditions();
    fluid2_.correctBoundaryConditions();

    //  Set the normalized phase fraction fields
    fluid1_.normalized() = fluid1_/movingAlpha_;
    fluid2_.normalized() = fluid2_/movingAlpha_;

    //  Fluid mass to which the pressure of closed compressible volumes is
    //  corrected (updatePP_rghRho_2p.H): the mass of the start time
    initialFluidMass_ =
        fvc::domainIntegrate(fluid1_*fluid1_.rho() + fluid2_*fluid2_.rho());

    //  Set the bothPhasesArePresent_ flag for the first time step. It is
    //  updated in maxDeltaT (choice of maxCoTwoPhase) and used to avoid
    //  alpha sub-cycles if only one phase is present
    bothPhasesArePresent_ =
    (
        max((fluid1_*fluid2_)()).value() >= 1e-4
    );

    //  Initialize the fluxes that depend on the phase fraction, alphaPhi
    //  and alphaRhoPhi, i.e. the volumetric (m3/s) and mass (kg/s) flow
    //  rates of each phase through the faces. This is done after the
    //  phase-fraction normalization step to ensure consistency. This step
    //  has an effect ONLY IF the alphaPhi, alphaRhoPhi fields were NOT found
    //  on disk
    fluid1_.initAlphaPhis();
    fluid2_.initAlphaPhis();

    //  Set the mixture volumetric flux (sum of the phase flow rates, m3/s)
    phi_ = fluid1_.alphaPhi() + fluid2_.alphaPhi();

    //  Create turbulence models. This is done outside of fluid constructors as
    //  turbulence models might require references to fields that do not exist
    //  yet (e.g. the Reynolds number between fluid and structure, or between
    //  the two fluids, which are in the FFPair/FSPair classes, that cannot be
    //  created before the fluids)
    fluid1_.constructTurbulenceModel();
    fluid2_.constructTurbulenceModel();

    //  Construct fluid diameter models
    fluid1_.constructDiameterModel();
    fluid2_.constructDiameterModel();

    Info << endl;
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

//  Solve according to flags
void Foam::solvers::twoPhase::correctPhysics()
{

    residual_=0;
    energyResidual_=0;

    bool solveEnergy(pimple_.dict().get<bool>("solveEnergy"));
    bool solveFluidMechanics(pimple_.dict().get<bool>("solveFluidMechanics"));

    while(pimple_.loop())
    {
        correctModels(true, true);

        if(solveFluidMechanics)
            correctFluidMechanics();

        if(solveEnergy)
            correctEnergy();

        Info << endl;
    }
}

void Foam::solvers::twoPhase::correctTightlyCoupledPhysics()
{
    energyResidual_=0;
    bool solveEnergy(pimple_.dict().get<bool>("solveEnergy"));
    correctModels(true,true);

    if(solveEnergy)
        correctEnergy();
}

void Foam::solvers::twoPhase::correctFluidMechanics()
{
    #include "alphaEqns_2p.H"
    #include "UEqns_2p.H"
    if (momentumMode_ == momentumMode::faceCentered)
    {
        #include "pEqnf_2p.H"
    }
    else
    {
        #include "pEqn_2p.H"
    }

    //  Continuity error adjustment and infos
    correctContErrs();
    printContErrs();
    calcCumulContErrs();
}

void Foam::solvers::twoPhase::correctEnergy()
{

    #include "EEqns_2p.H"


}

void Foam::solvers::twoPhase::correctModels
(
    bool solveFluidDynamics,
    bool solveEnergy
)
{
    this->correctRegimeMaps();
    FFPair_.correct(solveFluidDynamics, solveEnergy);
    F1SPair_.correct(solveFluidDynamics, solveEnergy);
    F2SPair_.correct(solveFluidDynamics, solveEnergy);
    if (twoPhaseDragFactorPtr_)
        twoPhaseDragFactorPtr_->correct();
}

void Foam::solvers::twoPhase::correctCourant()
{
    CoNum_ = 0.0;
    meanCoNum_ = 0.0;

    scalarField sumPhi
    (
        fvc::surfaceSum(mag(phi_))().primitiveField()/
        movingAlpha_.primitiveField()
    );

    CoNum_ = 0.5*gMax(sumPhi/mesh_.V().field())*runTime_.deltaTValue();

    meanCoNum_ =
        0.5*(gSum(sumPhi)/gSum(mesh_.V().field()))*runTime_.deltaTValue();

    Info<< "Courant Number (avg max) = " << meanCoNum_
        << " " << CoNum_ << endl;

    //- Courant number of the relative velocity. The phase fluxes phi1, phi2
    //  are fluxes of the interstitial velocities, so that, unlike the
    //  mixture flux above, they are not divided by the fluid fraction (as
    //  OpenFOAM's reactingTwoPhaseEulerFoam, CourantNos.H)
    scalar UrCoNum =
        0.5*gMax
        (
            fvc::surfaceSum
            (
                mag(fluid1_.phi()-fluid2_.phi())
            )().primitiveField()/
            mesh_.V().field()
        )*runTime_.deltaTValue();

    Info<< "Max Ur Courant Number = " << UrCoNum << endl;

    CoNum_ = max(CoNum_, UrCoNum);
}

scalar Foam::solvers::twoPhase::maxDeltaT()
{
    this->correctCourant();

    bool phase1(max(fluid1_).value() >= 1e-6);
    bool phase2(max(fluid2_).value() >= 1e-6);
    bothPhasesArePresent_ = (phase1 and phase2);

    scalar maxDeltaT =
        runTime_.controlDict().getOrDefault<scalar>("maxDeltaT", GREAT);

    scalar minDeltaT =
        runTime_.controlDict().getOrDefault<scalar>("minDeltaT", 1e-69);

    scalar maxCo =
        runTime_.controlDict().getOrDefault<scalar>("maxCo", 1.0);


    if (runTime_.controlDict().found("maxCoTwoPhase"))
    {
        scalar maxCoTwoPhase
        (
            runTime_.controlDict().get<scalar>("maxCoTwoPhase")
        );

        if (bothPhasesArePresent_) maxCo = maxCoTwoPhase;
        else
        {
            if (runTime_.controlDict().found("marginToPhaseChange"))
            {
                scalar marginToPhaseChange
                (
                    runTime_.controlDict().get<scalar>
                    (
                        "marginToPhaseChange"
                    )
                );

                //- Smallest distance to the interfacial temperature over
                //  the whole domain (all processors)
                scalar DT1
                (
                    gMin(mag(fluid1_.T()-FFPair_.iT())().primitiveField())
                );
                scalar DT2
                (
                    gMin(mag(fluid2_.T()-FFPair_.iT())().primitiveField())
                );
                if
                (
                    (
                        phase1 and !phase2 and DT1 < marginToPhaseChange
                    ) or
                    (
                        phase2 and !phase1 and DT2 < marginToPhaseChange
                    )
                )
                {
                    maxCo = maxCoTwoPhase;
                }
            }
        }
    }

    scalar f =
        std::abs
        (
            runTime_.controlDict().getOrDefault<scalar>
            (
                "maxDeltaTMaxRelInc",
                0.1
            )
        );
    scalar maxDeltaTFact = maxCo/(CoNum_ + SMALL);
    scalar deltaTFact =
        min
        (
            min
            (
                maxDeltaTFact,
                1.0 + f*maxDeltaTFact
            ),
            1.0 + f
        );
    return max(min(deltaTFact*runTime_.deltaTValue(),maxDeltaT),minDeltaT);

}


void Foam::solvers::twoPhase::correctContErrs()
{
    volScalarField& cE1(fluid1_.contErr());
    volScalarField& cE2(fluid2_.contErr());
    volScalarField& rho1(fluid1_.rho());
    volScalarField& rho2(fluid2_.rho());

    cE1 =
    (
        fvc::ddt(fluid1_, rho1)
    +   fvc::div(fluid1_.alphaRhoPhi())
    -   (fvOptions_(fluid1_, rho1) & rho1)
    );
    cE2 =
    (
        fvc::ddt(fluid2_, rho2)
    +   fvc::div(fluid2_.alphaRhoPhi())
    -   (fvOptions_(fluid2_, rho2) & rho2)
    );
    if (FFPair_.phaseChange())
    {
        cE1 += FFPair_.dmdt();
        cE2 -= FFPair_.dmdt();
    }

    cE1.correctBoundaryConditions();
    cE2.correctBoundaryConditions();
}


void Foam::solvers::twoPhase::printContErrs()
{
    volScalarField contErrRel1(fluid1_.contErr()/fluid1_.rho());
    volScalarField contErrRel2(fluid2_.contErr()/fluid2_.rho());

    Info<< "Instantaneous relative continuity errors ("
        << fluid1_.name() << " " << fluid2_.name() << ") = "
        << contErrRel1.weightedAverage(mesh_.V()).value() << " "
        << contErrRel2.weightedAverage(mesh_.V()).value() << " "
        << "1/s" << endl;
}

void Foam::solvers::twoPhase::calcCumulContErrs()
{
    if (pimple_.finalIter())
    {
        scalar& cumulContErr1(fluid1_.cumulContErr());
        scalar& cumulContErr2(fluid2_.cumulContErr());

        const volScalarField& cE1(fluid1_.contErr());
        const volScalarField& cE2(fluid2_.contErr());

        const scalarField& V(mesh_.V());
        const scalar& dt(mesh_.time().deltaTValue());

        scalar totV(0);
        scalar deltaCumulContErr1(0);
        scalar deltaCumulContErr2(0);

        forAll(V, i)
        {
            const scalar& Vi(V[i]);
            deltaCumulContErr1 += cE1[i]*Vi*dt;
            deltaCumulContErr2 += cE2[i]*Vi*dt;
            totV += Vi;
        }
        reduce(deltaCumulContErr1, sumOp<scalar>());
        reduce(deltaCumulContErr2, sumOp<scalar>());
        reduce(totV, sumOp<scalar>());

        cumulContErr1 += deltaCumulContErr1;
        cumulContErr2 += deltaCumulContErr2;

        Info<< "Cumulative continuity errors ("
            << fluid1_.name() << " " << fluid2_.name() << ") = "
            << (cumulContErr1/totV) << " " << (cumulContErr2/totV)
            << " kg/m3" << endl;
    }
}


// ************************************************************************* //