#include "LubchenkoInterfacialMomentumModel.H"
#include "LubchenkoKernels.H"

#include "FFPair.H"
#include "LogarithmicInterfacialMomentumModel.H"
#include "ShaverPodowskiInterfacialMomentumModel.H"

#include "addToRunTimeSelectionTable.H"
#include "fvCFD.H"
#include "wallDist.H"
#include "zeroGradientFvPatchFields.H"

namespace Foam
{
namespace interfacialMomentumModels
{
    defineTypeNameAndDebug
    (
        LubchenkoInterfacialMomentumModel,
        0
    );

    addToRunTimeSelectionTable
    (
        interfacialMomentumModel,
        LubchenkoInterfacialMomentumModel,
        interfacialMomentumModels
    );
}
}


// * * * * * * * * * Lubchenko compiled kernels * * * * * * * * //

Foam::scalar
Foam::interfacialMomentumModels::
LubchenkoKernels::geometricGradientFactor
(
    const scalar wallDistance,
    const scalar bubbleDiameter
)
{
    if
    (
        bubbleDiameter <= VSMALL
     || wallDistance <= VSMALL
     || wallDistance >= 0.5*bubbleDiameter
    )
    {
        return 0.0;
    }

    return
        (
            bubbleDiameter
          - 2.0*wallDistance
        )
       /(
            wallDistance
           *(
                bubbleDiameter
              - wallDistance
            )
        );
}


Foam::vector
Foam::interfacialMomentumModels::
LubchenkoKernels::wallDriftVelocity
(
    const scalar turbulentDiffusivity,
    const scalar alphaContinuous,
    const scalar geometricFactor,
    const vector& wallNormalAway
)
{
    if
    (
        turbulentDiffusivity <= 0.0
     || alphaContinuous <= VSMALL
     || geometricFactor <= 0.0
    )
    {
        return Zero;
    }

    return
        turbulentDiffusivity
       *geometricFactor
       /alphaContinuous
       *wallNormalAway;
}


Foam::vector
Foam::interfacialMomentumModels::
LubchenkoKernels::forceOnContinuous
(
    const scalar linearizedDragCoefficient,
    const vector& wallDriftVelocity
)
{
    return
       -linearizedDragCoefficient
       *wallDriftVelocity;
}


// * * * * * * * * * Runtime model * * * * * * * * * //

Foam::interfacialMomentumModels::
LubchenkoInterfacialMomentumModel::
LubchenkoInterfacialMomentumModel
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

    dispersedPhaseName_
    (
        dict.get<word>("dispersedPhase")
    ),

    continuousPhaseName_
    (
        dict.get<word>("continuousPhase")
    ),

    residualAlpha_(SMALL),

    minBubbleDiameter_(SMALL),

    logarithmicModelPtr_(nullptr),

    yOverDb_
    (
        IOobject
        (
            IOobject::groupName
            (
                "yOverDb",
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
            dimless,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    geometricFactor_
    (
        IOobject
        (
            IOobject::groupName
            (
                "geometricFactor",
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
            dimless/dimLength,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    activeMask_
    (
        IOobject
        (
            IOobject::groupName
            (
                "activeMask",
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
            dimless,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    wallNormalAway_
    (
        IOobject
        (
            IOobject::groupName
            (
                "wallNormalAway",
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
            dimless,
            Zero
        ),
        zeroGradientFvPatchVectorField::typeName
    ),

    wallDriftVelocity_
    (
        IOobject
        (
            IOobject::groupName
            (
                "vWL",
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
            << " is not part of pair "
            << pair_.name()
            << exit(FatalIOError);
    }

    if (!continuousPtr)
    {
        FatalIOErrorInFunction(dict)
            << "Continuous phase "
            << continuousPhaseName_
            << " is not part of pair "
            << pair_.name()
            << exit(FatalIOError);
    }

    if
    (
        dispersedPhaseName_
     == continuousPhaseName_
    )
    {
        FatalIOErrorInFunction(dict)
            << "dispersedPhase and continuousPhase "
            << "must be different"
            << exit(FatalIOError);
    }

    residualAlpha_ =
        continuousPtr->residualAlpha().value();

    if (residualAlpha_ <= 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "Continuous-phase residualAlpha must "
            << "be positive"
            << exit(FatalIOError);
    }

    if
    (
       !pair_.hasTurbulentDispersionMomentumModel()
    )
    {
        FatalIOErrorInFunction(dict)
            << "Lubchenko requires an active "
            << "turbulentDispersion model"
            << exit(FatalIOError);
    }

    logarithmicModelPtr_ =
        dynamic_cast
        <
            const
            LogarithmicInterfacialMomentumModel*
        >
        (
            &
            pair_.turbulentDispersionMomentumModel()
        );

    if (!logarithmicModelPtr_)
    {
        FatalIOErrorInFunction(dict)
            << "Lubchenko presently requires the "
            << "logarithmic logarithmic turbulent-dispersion "
            << "model"
            << exit(FatalIOError);
    }

    if (!pair_.hasLiftMomentumModel())
    {
        FatalIOErrorInFunction(dict)
            << "Lubchenko requires the "
            << "ShaverPodowski lift model"
            << exit(FatalIOError);
    }

    const
        ShaverPodowskiInterfacialMomentumModel*
        podowskiPtr =
            dynamic_cast
            <
                const
                ShaverPodowskiInterfacialMomentumModel*
            >
            (
                &pair_.liftMomentumModel()
            );

    if (!podowskiPtr)
    {
        FatalIOErrorInFunction(dict)
            << "Lubchenko requires the "
            << "ShaverPodowski near-wall lift "
            << "correction"
            << exit(FatalIOError);
    }

    Info<< nl
        << "Lubchenko wall lubrication" << nl
        << "    dispersed phase      : "
        << dispersedPhaseName_ << nl
        << "    continuous phase     : "
        << continuousPhaseName_ << nl
        << "    turbulent dispersion : logarithmic" << nl
        << "    lift correction      : ShaverPodowski" << nl
        << "    activation range     : y/db < 0.5" << nl
        << "    calibration constants: none" << nl
        << endl;
}


void
Foam::interfacialMomentumModels::
LubchenkoInterfacialMomentumModel::correct()
{
    const fluid& dispersed =
        *pair_.getFluidPtr(dispersedPhaseName_);

    const fluid& continuous =
        *pair_.getFluidPtr(continuousPhaseName_);

    const volScalarField& alphaC =
        continuous;

    const volScalarField& db =
        dispersed.Dh();

    const volScalarField& DTD =
        logarithmicModelPtr_->turbulentDiffusivity();

    const volScalarField& AD =
        logarithmicModelPtr_
            ->linearizedDragCoefficientField();

    const wallDist& wallDistance =
        wallDist::New(mesh_);

    const volScalarField& y =
        wallDistance.y();

    // wallDist.n() is seeded from the outward-facing
    // wall-patch normals. Its negative therefore points
    // away from the wall and into the fluid domain.
    const volVectorField& wallNormalOutward =
        wallDistance.n();

    const scalar forceOnFluid1Sign =
        (
            continuousPhaseName_
         == pair_.fluid1().name()
        )
      ? 1.0
      : -1.0;

    forAll(force_, celli)
    {
        const scalar diameter =
            max
            (
                db[celli],
                minBubbleDiameter_
            );

        const scalar wallY =
            y[celli];

        yOverDb_[celli] =
            wallY/diameter;

        geometricFactor_[celli] =
            LubchenkoKernels::
                geometricGradientFactor
                (
                    wallY,
                    diameter
                );

        activeMask_[celli] =
            geometricFactor_[celli] > 0.0
          ? 1.0
          : 0.0;

        vector normalAway =
           -wallNormalOutward[celli];

        const scalar normalMagnitude =
            mag(normalAway);

        if (normalMagnitude > VSMALL)
        {
            normalAway /= normalMagnitude;
        }
        else
        {
            normalAway = Zero;
        }

        wallNormalAway_[celli] =
            normalAway;

        wallDriftVelocity_[celli] =
            LubchenkoKernels::
                wallDriftVelocity
                (
                    DTD[celli],
                    max
                    (
                        alphaC[celli],
                        residualAlpha_
                    ),
                    geometricFactor_[celli],
                    normalAway
                );

        const vector forceContinuous =
            LubchenkoKernels::
                forceOnContinuous
                (
                    AD[celli],
                    wallDriftVelocity_[celli]
                );

        force_[celli] =
            forceOnFluid1Sign
           *forceContinuous;
    }

    yOverDb_.correctBoundaryConditions();
    geometricFactor_.correctBoundaryConditions();
    activeMask_.correctBoundaryConditions();
    wallNormalAway_.correctBoundaryConditions();
    wallDriftVelocity_.correctBoundaryConditions();
    force_.correctBoundaryConditions();
}
