#include "LopezDeBertodanoInterfacialMomentumModel.H"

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
        LopezDeBertodanoInterfacialMomentumModel,
        0
    );

    addToRunTimeSelectionTable
    (
        interfacialMomentumModel,
        LopezDeBertodanoInterfacialMomentumModel,
        interfacialMomentumModels
    );
}
}


// ------------------------------------------------------------------------- //
// Lopez de Bertodano turbulent-dispersion kernel
// ------------------------------------------------------------------------- //

Foam::vector
Foam::interfacialMomentumModels::
LopezDeBertodanoInterfacialMomentumModel::forceOnDispersed
(
    const scalar Ctd,
    const scalar rhoC,
    const scalar kC,
    const vector& gradAlphaD
)
{
    return
       -Ctd
       *rhoC
       *kC
       *gradAlphaD;
}


// ------------------------------------------------------------------------- //
// Constructor
// ------------------------------------------------------------------------- //

Foam::interfacialMomentumModels::
LopezDeBertodanoInterfacialMomentumModel::
LopezDeBertodanoInterfacialMomentumModel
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

    Ctd_
    (
        dict.get<scalar>("Ctd")
    ),

    dispersedPhaseName_
    (
        dict.get<word>("dispersedPhase")
    ),

    continuousPhaseName_
    (
        dict.get<word>("continuousPhase")
    ),

    coefficient_
    (
        IOobject
        (
            IOobject::groupName
            (
                "CtdRhoK",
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

    if
    (
       !dispersedPtr->isGas()
     || !continuousPtr->isLiquid()
    )
    {
        FatalIOErrorInFunction(dict)
            << "LopezDeBertodano currently implements the "
            << "dispersed-gas / continuous-liquid small-bubble "
            << "closure."
            << exit(FatalIOError);
    }

    if (Ctd_ < 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "Ctd must be non-negative"
            << exit(FatalIOError);
    }

    Info<< nl
        << "Lopez de Bertodano turbulent dispersion" << nl
        << "    dispersed phase      : "
        << dispersedPhaseName_ << nl
        << "    continuous phase     : "
        << continuousPhaseName_ << nl
        << "    Ctd                  : "
        << Ctd_ << nl
        << endl;
}


// ------------------------------------------------------------------------- //
// Update
// ------------------------------------------------------------------------- //

void
Foam::interfacialMomentumModels::
LopezDeBertodanoInterfacialMomentumModel::correct()
{
    const fluid& dispersed =
        *pair_.getFluidPtr(dispersedPhaseName_);

    const fluid& continuous =
        *pair_.getFluidPtr(continuousPhaseName_);

    const volScalarField& alphaD =
        dispersed;

    const volScalarField& rhoC =
        continuous.rho();

    const tmp<volScalarField> tkC
    (
        continuous.turbulence().k()
    );

    const volScalarField& kC =
        tkC();

    gradAlphaD_ =
        fvc::grad(alphaD);

    gradAlphaD_.correctBoundaryConditions();

    forAll(coefficient_, celli)
    {
        coefficient_[celli] =
            Ctd_
           *rhoC[celli]
           *max(kC[celli], scalar(0));
    }

    coefficient_.correctBoundaryConditions();

    // force_ stores force acting on fluid1 due to fluid2.
    //
    // The original closure below is the force acting on the
    // dispersed phase:
    //
    // M_TD,d = -Ctd*rho_c*k_c*grad(alpha_d)
    //
    const scalar forceOnFluid1Sign =
        (
            dispersedPhaseName_
         == pair_.fluid1().name()
        )
      ? 1.0
      : -1.0;

    forAll(force_, celli)
    {
        force_[celli] =
            forceOnFluid1Sign
           *forceOnDispersed
            (
                Ctd_,
                rhoC[celli],
                max(kC[celli], scalar(0)),
                gradAlphaD_[celli]
            );
    }

    force_.correctBoundaryConditions();
}
