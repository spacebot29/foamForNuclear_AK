#include "LogarithmicInterfacialMomentumModel.H"

#include "FFPair.H"
#include "addToRunTimeSelectionTable.H"
#include "fvCFD.H"
#include "zeroGradientFvPatchFields.H"

namespace Foam
{
namespace interfacialMomentumModels
{
    defineTypeNameAndDebug
    (
        LogarithmicInterfacialMomentumModel,
        0
    );

    addToRunTimeSelectionTable
    (
        interfacialMomentumModel,
        LogarithmicInterfacialMomentumModel,
        interfacialMomentumModels
    );
}
}


Foam::scalar
Foam::interfacialMomentumModels::
LogarithmicInterfacialMomentumModel::
isotropicDiffusivity
(
    const scalar calibrationConstant,
    const scalar nutContinuous,
    const scalar prandtlNumber
)
{
    return
        calibrationConstant
       *nutContinuous
       /prandtlNumber;
}


Foam::scalar
Foam::interfacialMomentumModels::
LogarithmicInterfacialMomentumModel::
linearizedDragCoefficient
(
    const scalar CdRe,
    const scalar nuContinuous,
    const scalar bubbleDiameter,
    const scalar rhoContinuous,
    const scalar alphaDispersed
)
{
    return
        0.75
       *CdRe
       *nuContinuous
       /sqr(bubbleDiameter)
       *rhoContinuous
       *alphaDispersed;
}


Foam::vector
Foam::interfacialMomentumModels::
LogarithmicInterfacialMomentumModel::
driftVelocity
(
    const scalar diffusivity,
    const vector& gradLogAlphaDispersed,
    const vector& gradLogAlphaContinuous
)
{
    return
        diffusivity
       *(
            gradLogAlphaDispersed
          - gradLogAlphaContinuous
        );
}


Foam::vector
Foam::interfacialMomentumModels::
LogarithmicInterfacialMomentumModel::
forceOnContinuous
(
    const scalar linearizedDragCoefficient,
    const vector& driftVelocity
)
{
    return
        linearizedDragCoefficient
       *driftVelocity;
}


Foam::interfacialMomentumModels::
LogarithmicInterfacialMomentumModel::
LogarithmicInterfacialMomentumModel
(
    const word& modelName,
    const FFPair& pair,
    const dictionary& dict
)
:
    interfacialMomentumModel
    (
        modelName,
        pair,
        dict
    ),

    calibrationConstant_
    (
        dict.lookupOrDefault<scalar>
        (
            "calibrationConstant",
            1.0
        )
    ),

    prandtlNumber_
    (
        dict.lookupOrDefault<scalar>
        (
            "prandtlNumber",
            1.0
        )
    ),

    residualAlpha_
    (
        dict.lookupOrDefault<scalar>
        (
            "residualAlpha",
            -1.0
        )
    ),

    minBubbleDiameter_
    (
        dict.lookupOrDefault<scalar>
        (
            "minBubbleDiameter",
            SMALL
        )
    ),

    useVolumeFractionSmoothing_
    (
        dict.lookupOrDefault<Switch>
        (
            "useVolumeFractionSmoothing",
            false
        )
    ),

    useTensorialDiffusivity_
    (
        dict.lookupOrDefault<Switch>
        (
            "useTensorialDiffusivity",
            false
        )
    ),

    dispersedPhaseName_
    (
        dict.get<word>("dispersedPhase")
    ),

    continuousPhaseName_
    (
        dict.get<word>("continuousPhase")
    ),

    DTD_
    (
        IOobject
        (
            IOobject::groupName
            (
                "DTD",
                modelName
            ),
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar
        (
            "zero",
            dimArea/dimTime,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    AD_
    (
        IOobject
        (
            IOobject::groupName
            (
                "AD",
                modelName
            ),
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedScalar
        (
            "zero",
            dimDensity/dimTime,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    gradLogAlphaD_
    (
        IOobject
        (
            IOobject::groupName
            (
                "gradLogAlphaD",
                modelName
            ),
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedVector
        (
            "zero",
            dimless/dimLength,
            Zero
        ),
        zeroGradientFvPatchVectorField::typeName
    ),

    gradLogAlphaC_
    (
        IOobject
        (
            IOobject::groupName
            (
                "gradLogAlphaC",
                modelName
            ),
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedVector
        (
            "zero",
            dimless/dimLength,
            Zero
        ),
        zeroGradientFvPatchVectorField::typeName
    ),

    vTD_
    (
        IOobject
        (
            IOobject::groupName
            (
                "vTD",
                modelName
            ),
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedVector
        (
            "zero",
            dimVelocity,
            Zero
        ),
        zeroGradientFvPatchVectorField::typeName
    )
{
    const fluid* dispersedPtr =
        pair_.getFluidPtr(dispersedPhaseName_);

    const fluid* continuousPtr =
        pair_.getFluidPtr(continuousPhaseName_);

    if (!dispersedPtr)
    {
        FatalIOErrorInFunction(dict)
            << "Dispersed phase "
            << dispersedPhaseName_
            << " is not part of phase pair "
            << pair_.name()
            << exit(FatalIOError);
    }

    if (!continuousPtr)
    {
        FatalIOErrorInFunction(dict)
            << "Continuous phase "
            << continuousPhaseName_
            << " is not part of phase pair "
            << pair_.name()
            << exit(FatalIOError);
    }

    if (dispersedPhaseName_ == continuousPhaseName_)
    {
        FatalIOErrorInFunction(dict)
            << "dispersedPhase and continuousPhase "
            << "must be different"
            << exit(FatalIOError);
    }

    if (!pair_.hasDragModel())
    {
        FatalIOErrorInFunction(dict)
            << "logarithmic logarithmic turbulent dispersion "
            << "requires an active drag model for pair "
            << pair_.name()
            << exit(FatalIOError);
    }

    if (calibrationConstant_ < 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "calibrationConstant must be non-negative"
            << exit(FatalIOError);
    }

    if (prandtlNumber_ <= 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "prandtlNumber must be positive"
            << exit(FatalIOError);
    }

    if (residualAlpha_ < 0.0)
    {
        residualAlpha_ =
            dispersedPtr->residualAlpha().value();
    }

    if (residualAlpha_ <= 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "residualAlpha must be positive"
            << exit(FatalIOError);
    }

    if (minBubbleDiameter_ <= 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "minBubbleDiameter must be positive"
            << exit(FatalIOError);
    }

    if (useVolumeFractionSmoothing_)
    {
        FatalIOErrorInFunction(dict)
            << "useVolumeFractionSmoothing=true is not yet "
            << "implemented. commercial reference implementation defaults this option "
            << "to false."
            << exit(FatalIOError);
    }

    if (useTensorialDiffusivity_)
    {
        FatalIOErrorInFunction(dict)
            << "useTensorialDiffusivity=true requires a "
            << "Reynolds-stress turbulence model and is not "
            << "implemented in the present k-epsilon baseline."
            << exit(FatalIOError);
    }
}


void
Foam::interfacialMomentumModels::
LogarithmicInterfacialMomentumModel::correct()
{
    const fluid& dispersed =
        *pair_.getFluidPtr(dispersedPhaseName_);

    const fluid& continuous =
        *pair_.getFluidPtr(continuousPhaseName_);

    const volScalarField& alphaD = dispersed;
    const volScalarField& alphaC = continuous;

    const volScalarField& diameterD =
        dispersed.Dh();

    const volScalarField& rhoC =
        continuous.rho();

    const volScalarField& CdRe =
        pair_.CdRe();

    const tmp<volScalarField> tNuC
    (
        continuous.thermo().nu()
    );

    const volScalarField& nuC =
        tNuC();

    const tmp<volScalarField> tNutC
    (
        continuous.turbulence().nut()
    );

    const volScalarField& nutC =
        tNutC();

    const dimensionedScalar alphaMinimum
    (
        "residualAlpha",
        dimless,
        residualAlpha_
    );

    const tmp<volScalarField> tLogAlphaD
    (
        log(max(alphaD, alphaMinimum))
    );

    const tmp<volScalarField> tLogAlphaC
    (
        log(max(alphaC, alphaMinimum))
    );

    gradLogAlphaD_ =
        fvc::grad(tLogAlphaD());

    gradLogAlphaC_ =
        fvc::grad(tLogAlphaC());

    gradLogAlphaD_.correctBoundaryConditions();
    gradLogAlphaC_.correctBoundaryConditions();

    forAll(DTD_, celli)
    {
        DTD_[celli] =
            isotropicDiffusivity
            (
                calibrationConstant_,
                nutC[celli],
                prandtlNumber_
            );

        AD_[celli] =
            linearizedDragCoefficient
            (
                CdRe[celli],
                nuC[celli],
                max
                (
                    diameterD[celli],
                    minBubbleDiameter_
                ),
                rhoC[celli],
                max(alphaD[celli], scalar(0.0))
            );

        vTD_[celli] =
            driftVelocity
            (
                DTD_[celli],
                gradLogAlphaD_[celli],
                gradLogAlphaC_[celli]
            );
    }

    DTD_.correctBoundaryConditions();
    AD_.correctBoundaryConditions();
    vTD_.correctBoundaryConditions();

    // logarithmic convention:
    // F_TD is first constructed as the force acting on the
    // continuous phase due to the dispersed phase.
    const scalar forceOnFluid1Sign =
        (
            continuousPhaseName_
         == pair_.fluid1().name()
        )
      ? 1.0
      : -1.0;

    forAll(force_, celli)
    {
        force_[celli] =
            forceOnFluid1Sign
           *forceOnContinuous
            (
                AD_[celli],
                vTD_[celli]
            );
    }

    force_.correctBoundaryConditions();
}
