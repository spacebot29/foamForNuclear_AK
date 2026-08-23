#include "constantLiftInterfacialMomentumModel.H"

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
        constantLiftInterfacialMomentumModel,
        0
    );

    addToRunTimeSelectionTable
    (
        interfacialMomentumModel,
        constantLiftInterfacialMomentumModel,
        interfacialMomentumModels
    );
}
}


Foam::vector
Foam::interfacialMomentumModels::
constantLiftInterfacialMomentumModel::liftForceDensity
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
constantLiftInterfacialMomentumModel::
constantLiftInterfacialMomentumModel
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
        dict.get<scalar>("Cl")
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
            "Cl",
            dimless,
            Cl0_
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

    Info<< nl
        << "Constant lift model" << nl
        << "    dispersed phase  : "
        << dispersedPhaseName_ << nl
        << "    continuous phase : "
        << continuousPhaseName_ << nl
        << "    Cl               : "
        << Cl0_ << nl
        << endl;
}


void
Foam::interfacialMomentumModels::
constantLiftInterfacialMomentumModel::correct()
{
    const fluid& dispersed =
        *pair_.getFluidPtr(dispersedPhaseName_);

    const fluid& continuous =
        *pair_.getFluidPtr(continuousPhaseName_);

    const volScalarField& alphaD =
        dispersed;

    const volScalarField& rhoC =
        continuous.rho();

    const volVectorField& Ud =
        dispersed.U();

    const volVectorField& Uc =
        continuous.U();

    Cl_ =
        dimensionedScalar
        (
            "Cl",
            dimless,
            Cl0_
        );

    Cl_.correctBoundaryConditions();

    const tmp<volVectorField> tContinuousVorticity
    (
        fvc::curl(Uc)
    );

    const volVectorField& continuousVorticity =
        tContinuousVorticity();

    // The common framework stores the force acting on fluid1
    // due to fluid2.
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
                Cl0_,
                alphaD[celli],
                rhoC[celli],
                Ud[celli] - Uc[celli],
                continuousVorticity[celli]
            );
    }

    force_.correctBoundaryConditions();
}
