#include "ShaverPodowskiInterfacialMomentumModel.H"

#include "FFPair.H"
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
        ShaverPodowskiInterfacialMomentumModel,
        0
    );

    addToRunTimeSelectionTable
    (
        interfacialMomentumModel,
        ShaverPodowskiInterfacialMomentumModel,
        interfacialMomentumModels
    );
}
}


Foam::scalar
Foam::interfacialMomentumModels::
ShaverPodowskiInterfacialMomentumModel::dampingFactor
(
    const scalar eta
)
{
    if (eta < 0.5)
    {
        return 0.0;
    }

    if (eta <= 1.0)
    {
        const scalar xi = 2.0*eta - 1.0;

        return
            3.0*sqr(xi)
          - 2.0*xi*sqr(xi);
    }

    return 1.0;
}


Foam::vector
Foam::interfacialMomentumModels::
ShaverPodowskiInterfacialMomentumModel::liftForceDensity
(
    const scalar Cl,
    const scalar alphaD,
    const scalar rhoC,
    const vector& relativeVelocity,
    const vector& continuousVorticity
)
{
    return
        Cl
       *alphaD
       *rhoC
       *(relativeVelocity ^ continuousVorticity);
}


Foam::interfacialMomentumModels::
ShaverPodowskiInterfacialMomentumModel::
ShaverPodowskiInterfacialMomentumModel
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

    Cl0_
    (
        dict.lookupOrDefault<scalar>
        (
            "Cl0",
            0.025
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

    Cl_
    (
        IOobject
        (
            IOobject::groupName
            (
                "Cl",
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

    wallDamping_
    (
        IOobject
        (
            IOobject::groupName
            (
                "wallDamping",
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

    if (Cl0_ < 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "Cl0 must be non-negative"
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
ShaverPodowskiInterfacialMomentumModel::correct()
{
    const fluid& dispersed =
        *pair_.getFluidPtr(dispersedPhaseName_);

    const fluid& continuous =
        *pair_.getFluidPtr(continuousPhaseName_);

    const volScalarField& alphaD = dispersed;
    const volScalarField& rhoC = continuous.rho();

    const volVectorField& Ud = dispersed.U();
    const volVectorField& Uc = continuous.U();

    const volScalarField& db = dispersed.Dh();

    const volScalarField& y =
        wallDist::New(mesh_).y();

    yOverDb_ =
        y
       /max
        (
            db,
            dimensionedScalar
            (
                "minBubbleDiameter",
                dimLength,
                minBubbleDiameter_
            )
        );

    forAll(Cl_, celli)
    {
        const scalar damping =
            dampingFactor(yOverDb_[celli]);

        wallDamping_[celli] = damping;
        Cl_[celli] = Cl0_*damping;
    }

    wallDamping_.correctBoundaryConditions();
    Cl_.correctBoundaryConditions();
    yOverDb_.correctBoundaryConditions();

    const tmp<volVectorField> tContinuousVorticity
    (
        fvc::curl(Uc)
    );

    const volVectorField& continuousVorticity =
        tContinuousVorticity();

    // The common framework stores force acting on
    // fluid1 due to fluid2.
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
           *liftForceDensity
            (
                Cl_[celli],
                alphaD[celli],
                rhoC[celli],
                Ud[celli] - Uc[celli],
                continuousVorticity[celli]
            );
    }

    force_.correctBoundaryConditions();
}
