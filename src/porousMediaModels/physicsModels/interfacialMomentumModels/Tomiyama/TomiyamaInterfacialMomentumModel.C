#include "TomiyamaInterfacialMomentumModel.H"

#include "FFPair.H"
#include "addToRunTimeSelectionTable.H"
#include "fvCFD.H"
#include "uniformDimensionedFields.H"
#include "zeroGradientFvPatchFields.H"

namespace Foam
{
namespace interfacialMomentumModels
{
    defineTypeNameAndDebug
    (
        TomiyamaInterfacialMomentumModel,
        0
    );

    addToRunTimeSelectionTable
    (
        interfacialMomentumModel,
        TomiyamaInterfacialMomentumModel,
        interfacialMomentumModels
    );
}
}


// ------------------------------------------------------------------------- //
// Tomiyama lift-correlation kernels
// ------------------------------------------------------------------------- //

Foam::scalar
Foam::interfacialMomentumModels::
TomiyamaInterfacialMomentumModel::eotvosNumber
(
    const scalar gravityMagnitude,
    const scalar rhoContinuous,
    const scalar rhoDispersed,
    const scalar bubbleDiameter,
    const scalar surfaceTension
)
{
    return
        gravityMagnitude
       *max
        (
            rhoContinuous - rhoDispersed,
            scalar(0)
        )
       *sqr(bubbleDiameter)
       /surfaceTension;
}


Foam::scalar
Foam::interfacialMomentumModels::
TomiyamaInterfacialMomentumModel::aspectRatio
(
    const scalar Eo
)
{
    const scalar EoLimited =
        max(Eo, scalar(0));

    return
        1.0
       /(
            1.0
          + 0.163*pow(EoLimited, 0.757)
        );
}


Foam::scalar
Foam::interfacialMomentumModels::
TomiyamaInterfacialMomentumModel::modifiedEotvos
(
    const scalar Eo
)
{
    const scalar E =
        aspectRatio(Eo);

    return
        max(Eo, scalar(0))
       *pow(E, -2.0/3.0);
}


Foam::scalar
Foam::interfacialMomentumModels::
TomiyamaInterfacialMomentumModel::polynomialBranch
(
    const scalar Eod
)
{
    return
        0.00105*pow3(Eod)
      - 0.0159*sqr(Eod)
      - 0.0204*Eod
      + 0.474;
}


Foam::scalar
Foam::interfacialMomentumModels::
TomiyamaInterfacialMomentumModel::liftCoefficient
(
    const scalar Re,
    const scalar Eod
)
{
    const scalar f =
        polynomialBranch(Eod);

    if (Eod < 4.0)
    {
        return min
        (
            0.288
           *tanh
            (
                0.121*Re
            ),
            f
        );
    }

    if (Eod <= 10.7)
    {
        return f;
    }

    FatalErrorInFunction
        << "Tomiyama lift correlation requested outside its "
        << "implemented range: modified Eotvos number Eod = "
        << Eod << ". The Tomiyama correlation implemented here "
        << "is limited to Eod <= 10.7."
        << exit(FatalError);

    return 0.0;
}


Foam::vector
Foam::interfacialMomentumModels::
TomiyamaInterfacialMomentumModel::liftForceDensity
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


// ------------------------------------------------------------------------- //
// Constructor
// ------------------------------------------------------------------------- //

Foam::interfacialMomentumModels::
TomiyamaInterfacialMomentumModel::
TomiyamaInterfacialMomentumModel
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

    surfaceTension_
    (
        dict.get<scalar>("surfaceTension")
    ),

    gravityMagnitude_
    (
        dict.lookupOrDefault<scalar>
        (
            "gravityMagnitude",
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

    Eo_
    (
        IOobject
        (
            IOobject::groupName
            (
                "Eo",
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

    Eod_
    (
        IOobject
        (
            IOobject::groupName
            (
                "Eod",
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
            << "Tomiyama lift requires dispersed gas "
            << "and continuous liquid."
            << exit(FatalIOError);
    }

    if (surfaceTension_ <= 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "surfaceTension must be positive"
            << exit(FatalIOError);
    }

    if (minBubbleDiameter_ <= 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "minBubbleDiameter must be positive"
            << exit(FatalIOError);
    }

    if (gravityMagnitude_ < 0.0)
    {
        if
        (
            mesh_.foundObject
            <
                uniformDimensionedVectorField
            >
            (
                "g"
            )
        )
        {
            const uniformDimensionedVectorField& g =
                mesh_.lookupObject
                <
                    uniformDimensionedVectorField
                >
                (
                    "g"
                );

            gravityMagnitude_ =
                mag(g.value());
        }
        else
        {
            FatalIOErrorInFunction(dict)
                << "Tomiyama lift requires gravity. "
                << "No registered field named g was found, "
                << "and gravityMagnitude was not supplied."
                << exit(FatalIOError);
        }
    }

    if (gravityMagnitude_ <= SMALL)
    {
        FatalIOErrorInFunction(dict)
            << "Tomiyama lift requires nonzero gravity"
            << exit(FatalIOError);
    }

    Info<< nl
        << "Tomiyama lift" << nl
        << "    dispersed phase      : "
        << dispersedPhaseName_ << nl
        << "    continuous phase     : "
        << continuousPhaseName_ << nl
        << "    surface tension      : "
        << surfaceTension_ << " N/m" << nl
        << "    gravity magnitude    : "
        << gravityMagnitude_ << " m/s2" << nl
        << endl;
}


// ------------------------------------------------------------------------- //
// Update
// ------------------------------------------------------------------------- //

void
Foam::interfacialMomentumModels::
TomiyamaInterfacialMomentumModel::correct()
{
    const fluid& dispersed =
        *pair_.getFluidPtr(dispersedPhaseName_);

    const fluid& continuous =
        *pair_.getFluidPtr(continuousPhaseName_);

    const volScalarField& alphaD =
        dispersed;

    const volScalarField& rhoD =
        dispersed.rho();

    const volScalarField& rhoC =
        continuous.rho();

    const volScalarField& muC =
        continuous.mu();

    const volScalarField& db =
        dispersed.Dh();

    const volVectorField& Ud =
        dispersed.U();

    const volVectorField& Uc =
        continuous.U();

    const tmp<volVectorField> tContinuousVorticity
    (
        fvc::curl(Uc)
    );

    const volVectorField& continuousVorticity =
        tContinuousVorticity();

    // Common GeN-Foam convention:
    // force_ is the force acting on fluid1 due to fluid2.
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

        const scalar Eo =
            eotvosNumber
            (
                gravityMagnitude_,
                rhoC[celli],
                rhoD[celli],
                diameter,
                surfaceTension_
            );

        const scalar Eod =
            modifiedEotvos(Eo);

        const scalar Re =
            rhoC[celli]
           *mag
            (
                Ud[celli]
              - Uc[celli]
            )
           *diameter
           /max
            (
                muC[celli],
                VSMALL
            );

        const scalar Cl =
            liftCoefficient
            (
                Re,
                Eod
            );

        Eo_[celli] = Eo;
        Eod_[celli] = Eod;
        Cl_[celli] = Cl;

        force_[celli] =
            forceOnFluid1Sign
           *liftForceDensity
            (
                Cl,
                alphaD[celli],
                rhoC[celli],
                Ud[celli] - Uc[celli],
                continuousVorticity[celli]
            );
    }

    Eo_.correctBoundaryConditions();
    Eod_.correctBoundaryConditions();
    Cl_.correctBoundaryConditions();
    force_.correctBoundaryConditions();
}
