#include "BurnsInterfacialMomentumModel.H"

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
        BurnsInterfacialMomentumModel,
        0
    );

    addToRunTimeSelectionTable
    (
        interfacialMomentumModel,
        BurnsInterfacialMomentumModel,
        interfacialMomentumModels
    );
}
}


Foam::scalar
Foam::interfacialMomentumModels::
BurnsInterfacialMomentumModel::CdReFromDragFactor
(
    const scalar dragFactor,
    const scalar Re
)
{
    // GeN-Foam FF convention: dragFactor = 3/2 Cd.
    return (2.0/3.0)*dragFactor*Re;
}


Foam::scalar
Foam::interfacialMomentumModels::
BurnsInterfacialMomentumModel::diffusivity
(
    const scalar CdRe,
    const scalar nuC,
    const scalar nutC,
    const scalar diameterD,
    const scalar rhoC,
    const scalar alphaD,
    const scalar alphaC,
    const scalar sigma,
    const scalar residualAlpha
)
{
    return
        0.75
       *CdRe
       *nuC
       *nutC
       /(
            sigma
           *sqr(diameterD)
        )
       *rhoC
       *alphaD
       *(
            1.0/max(alphaD, residualAlpha)
          + 1.0/max(alphaC, residualAlpha)
        );
}


Foam::vector
Foam::interfacialMomentumModels::
BurnsInterfacialMomentumModel::forceOnContinuous
(
    const scalar diffusivity,
    const vector& gradAlphaD
)
{
    return diffusivity*gradAlphaD;
}


Foam::interfacialMomentumModels::
BurnsInterfacialMomentumModel::
BurnsInterfacialMomentumModel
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

    sigma_
    (
        dict.get<scalar>("sigma")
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

    dispersedPhaseName_
    (
        dict.get<word>("dispersedPhase")
    ),

    continuousPhaseName_
    (
        dict.get<word>("continuousPhase")
    ),

    D_
    (
        IOobject
        (
            IOobject::groupName
            (
                "D",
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
            dimPressure,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    gradAlphaD_
    (
        IOobject
        (
            IOobject::groupName
            (
                "gradAlphaD",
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
            << "Burns turbulent dispersion requires an active "
            << "fluid-fluid drag model for pair "
            << pair_.name()
            << exit(FatalIOError);
    }

    if (sigma_ <= 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "sigma must be positive"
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
}


void
Foam::interfacialMomentumModels::
BurnsInterfacialMomentumModel::correct()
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

    const volScalarField& nuC = tNuC();

    const tmp<volScalarField> tNutC
    (
        continuous.turbulence().nut()
    );

    const volScalarField& nutC = tNutC();

    forAll(D_, celli)
    {
        D_[celli] =
            diffusivity
            (
                CdRe[celli],
                nuC[celli],
                nutC[celli],
                max
                (
                    diameterD[celli],
                    minBubbleDiameter_
                ),
                rhoC[celli],
                alphaD[celli],
                alphaC[celli],
                sigma_,
                residualAlpha_
            );
    }

    D_.correctBoundaryConditions();

    gradAlphaD_ =
        fvc::grad(alphaD);

    gradAlphaD_.correctBoundaryConditions();

    // Standard Burns/OpenFOAM convention:
    //   +D*grad(alphaD) acts on the continuous phase,
    //   -D*grad(alphaD) acts on the dispersed phase.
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
                D_[celli],
                gradAlphaD_[celli]
            );
    }

    force_.correctBoundaryConditions();
}
