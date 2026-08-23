#include "TomiyamaModerateFFDragCoefficient.H"
#include "TomiyamaModerateKernels.H"

#include "FFPair.H"
#include "addToRunTimeSelectionTable.H"
#include "uniformDimensionedFields.H"
#include "zeroGradientFvPatchFields.H"

namespace Foam
{
namespace FFDragCoefficientModels
{
    defineTypeNameAndDebug
    (
        TomiyamaModerate,
        0
    );

    addToRunTimeSelectionTable
    (
        FFDragCoefficientModel,
        TomiyamaModerate,
        FFDragCoefficientModels
    );
}
}


// * * * * * * * * * Lightweight compiled kernel API  * * * * * * * * * //

Foam::scalar
Foam::FFDragCoefficientModels::
TomiyamaModerateKernels::eotvosNumber
(
    const scalar gravityMagnitude,
    const scalar rhoContinuous,
    const scalar rhoDispersed,
    const scalar bubbleDiameter,
    const scalar surfaceTension
)
{
    return TomiyamaModerate::eotvosNumber
    (
        gravityMagnitude,
        rhoContinuous,
        rhoDispersed,
        bubbleDiameter,
        surfaceTension
    );
}


Foam::scalar
Foam::FFDragCoefficientModels::
TomiyamaModerateKernels::sphericalBranch
(
    const scalar Re
)
{
    return TomiyamaModerate::sphericalBranch(Re);
}


Foam::scalar
Foam::FFDragCoefficientModels::
TomiyamaModerateKernels::deformationBranch
(
    const scalar Eo
)
{
    return TomiyamaModerate::deformationBranch(Eo);
}


Foam::scalar
Foam::FFDragCoefficientModels::
TomiyamaModerateKernels::dragCoefficient
(
    const scalar Re,
    const scalar Eo
)
{
    return TomiyamaModerate::dragCoefficient(Re, Eo);
}



Foam::scalar
Foam::FFDragCoefficientModels::
TomiyamaModerate::eotvosNumber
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
       *(rhoContinuous - rhoDispersed)
       *sqr(bubbleDiameter)
       /surfaceTension;
}


Foam::scalar
Foam::FFDragCoefficientModels::
TomiyamaModerate::sphericalBranch
(
    const scalar Re
)
{
    const scalar limitedRe =
        max(Re, VSMALL);

    return min
    (
        24.0
       *(
            1.0
          + 0.15*pow(limitedRe, 0.687)
        )
       /limitedRe,

        72.0/limitedRe
    );
}


Foam::scalar
Foam::FFDragCoefficientModels::
TomiyamaModerate::deformationBranch
(
    const scalar Eo
)
{
    const scalar limitedEo =
        max(Eo, scalar(0.0));

    return
        (8.0/3.0)
       *limitedEo
       /(limitedEo + 4.0);
}


Foam::scalar
Foam::FFDragCoefficientModels::
TomiyamaModerate::dragCoefficient
(
    const scalar Re,
    const scalar Eo
)
{
    return max
    (
        sphericalBranch(Re),
        deformationBranch(Eo)
    );
}


Foam::FFDragCoefficientModels::
TomiyamaModerate::TomiyamaModerate
(
    const FFPair& pair,
    const dictionary& dict,
    const objectRegistry& objReg
)
:
    FFDragCoefficientModel
    (
        pair,
        dict,
        objReg
    ),

    dispersedPhaseName_
    (
        dict.get<word>("dispersedPhase")
    ),

    continuousPhaseName_
    (
        dict.get<word>("continuousPhase")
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

    Eo_
    (
        IOobject
        (
            IOobject::groupName
            (
                "EoTomiyama",
                pair.name()
            ),
            pair.mesh().time().timeName(),
            pair.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        pair.mesh(),
        dimensionedScalar
        (
            "zero",
            dimless,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    CdSpherical_
    (
        IOobject
        (
            IOobject::groupName
            (
                "CdSphericalTomiyama",
                pair.name()
            ),
            pair.mesh().time().timeName(),
            pair.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        pair.mesh(),
        dimensionedScalar
        (
            "zero",
            dimless,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    CdDeformation_
    (
        IOobject
        (
            IOobject::groupName
            (
                "CdDeformationTomiyama",
                pair.name()
            ),
            pair.mesh().time().timeName(),
            pair.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        pair.mesh(),
        dimensionedScalar
        (
            "zero",
            dimless,
            0.0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),

    Cd_
    (
        IOobject
        (
            IOobject::groupName
            (
                "CdTomiyama",
                pair.name()
            ),
            pair.mesh().time().timeName(),
            pair.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        pair.mesh(),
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
       !dispersedPtr->isGas()
     || !continuousPtr->isLiquid()
    )
    {
        FatalIOErrorInFunction(dict)
            << "TomiyamaModerate requires a dispersed gas "
            << "and a continuous liquid. Received dispersed="
            << dispersedPhaseName_
            << ", continuous="
            << continuousPhaseName_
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
            objReg.foundObject
            <
                uniformDimensionedVectorField
            >
            (
                "g"
            )
        )
        {
            const uniformDimensionedVectorField& g =
                objReg.lookupObject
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
                << "TomiyamaModerate requires gravity. "
                << "No registered field named g was found, "
                << "and gravityMagnitude was not supplied."
                << exit(FatalIOError);
        }
    }

    if (gravityMagnitude_ <= SMALL)
    {
        FatalIOErrorInFunction(dict)
            << "TomiyamaModerate requires nonzero gravity"
            << exit(FatalIOError);
    }

    Info<< nl
        << "Tomiyama Moderate drag" << nl
        << "    dispersed phase      : "
        << dispersedPhaseName_ << nl
        << "    continuous phase     : "
        << continuousPhaseName_ << nl
        << "    surface tension      : "
        << surfaceTension_ << " N/m" << nl
        << "    gravity magnitude    : "
        << gravityMagnitude_ << " m/s2" << nl
        << "    correlation          : public Tomiyama "
        << "moderate-contamination equation" << nl
        << endl;
}


Foam::scalar
Foam::FFDragCoefficientModels::
TomiyamaModerate::physicalCd
(
    const label& celli
) const
{
    const fluid& dispersed =
        *pair_.getFluidPtr(dispersedPhaseName_);

    const fluid& continuous =
        *pair_.getFluidPtr(continuousPhaseName_);

    const scalar diameter =
        max
        (
            dispersed.Dh()[celli],
            minBubbleDiameter_
        );

    const scalar rhoContinuous =
        continuous.rho()[celli];

    const scalar rhoDispersed =
        dispersed.rho()[celli];

    const scalar Re =
        max
        (
            Re_[celli],
            VSMALL
        );

    const scalar Eo =
        eotvosNumber
        (
            gravityMagnitude_,
            rhoContinuous,
            rhoDispersed,
            diameter,
            surfaceTension_
        );

    const scalar CdSpherical =
        sphericalBranch(Re);

    const scalar CdDeformation =
        deformationBranch(Eo);

    const scalar Cd =
        max
        (
            CdSpherical,
            CdDeformation
        );

    Eo_[celli] =
        Eo;

    CdSpherical_[celli] =
        CdSpherical;

    CdDeformation_[celli] =
        CdDeformation;

    Cd_[celli] =
        Cd;

    return Cd;
}


Foam::scalar
Foam::FFDragCoefficientModels::
TomiyamaModerate::value
(
    const label& celli
) const
{
    // Historical GeN-Foam convention retained unchanged.
    return 1.5*physicalCd(celli);
}
