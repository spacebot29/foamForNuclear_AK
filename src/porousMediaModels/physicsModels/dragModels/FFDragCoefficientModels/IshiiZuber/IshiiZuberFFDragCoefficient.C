#include "IshiiZuberFFDragCoefficient.H"

#include "FFPair.H"
#include "addToRunTimeSelectionTable.H"
#include "uniformDimensionedFields.H"

namespace Foam
{
namespace FFDragCoefficientModels
{
    defineTypeNameAndDebug(IshiiZuber, 0);

    addToRunTimeSelectionTable
    (
        FFDragCoefficientModel,
        IshiiZuber,
        FFDragCoefficientModels
    );
}
}


Foam::FFDragCoefficientModels::IshiiZuber::IshiiZuber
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
            << "IshiiZuber requires dispersed gas "
            << "and continuous liquid."
            << exit(FatalIOError);
    }

    if (surfaceTension_ <= 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "surfaceTension must be positive."
            << exit(FatalIOError);
    }

    if (minBubbleDiameter_ <= 0.0)
    {
        FatalIOErrorInFunction(dict)
            << "minBubbleDiameter must be positive."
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

            gravityMagnitude_ = mag(g.value());
        }
        else
        {
            FatalIOErrorInFunction(dict)
                << "Cannot determine gravity magnitude. "
                << "Provide gravityMagnitude explicitly."
                << exit(FatalIOError);
        }
    }

    Info<< "IshiiZuber drag:" << nl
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


Foam::scalar
Foam::FFDragCoefficientModels::IshiiZuber::physicalCd
(
    const label& celli
) const
{
    const fluid& dispersed =
        *pair_.getFluidPtr(dispersedPhaseName_);

    const fluid& continuous =
        *pair_.getFluidPtr(continuousPhaseName_);

    const scalar alphaD =
        min
        (
            max(dispersed[celli], scalar(0)),
            scalar(1)
        );

    const scalar alphaC =
        max
        (
            1.0 - alphaD,
            scalar(1e-3)
        );

    const scalar diameter =
        max
        (
            dispersed.Dh()[celli],
            minBubbleDiameter_
        );

    const scalar rhoC =
        continuous.rho()[celli];

    const scalar rhoD =
        dispersed.rho()[celli];

    const scalar muC =
        max
        (
            continuous.mu()[celli],
            VSMALL
        );

    const scalar muD =
        max
        (
            dispersed.mu()[celli],
            VSMALL
        );

    const scalar Re =
        max
        (
            Re_[celli],
            VSMALL
        );

    // Ishii-Zuber mixture-viscosity correction
    const scalar muStar =
        (muD + 0.4*muC)
       /(muD + muC);

    const scalar muMix =
        muC
       *pow
        (
            alphaC,
            -2.5*muStar
        );

    const scalar ReM =
        max
        (
            Re*muC/muMix,
            VSMALL
        );

    // Ishii-Zuber spherical/viscous bubble regime
    const scalar CdSphere =
        24.0/ReM
       *(
            1.0
          + 0.1*pow(ReM, 0.75)
        );

    // Eotvos number
    const scalar Eo =
        max
        (
            gravityMagnitude_
           *(rhoC - rhoD)
           *sqr(diameter)
           /surfaceTension_,
            scalar(0)
        );

    scalar F =
        (muC/muMix)
       *sqrt(alphaC);

    F = max(F, scalar(1e-3));

    const scalar Ealpha =
        sqr
        (
            (
                1.0
              + 17.67*pow(F, 6.0/7.0)
            )
           /(18.67*F)
        );

    // Distorted-bubble branch
    const scalar CdEllipse =
        Ealpha
       *(2.0/3.0)
       *sqrt(Eo);

    // Spherical-cap branch
    const scalar CdCap =
        sqr(alphaC)
       *(8.0/3.0);

    return
        (CdEllipse > CdSphere)
      ? min(CdEllipse, CdCap)
      : CdSphere;
}


Foam::scalar
Foam::FFDragCoefficientModels::IshiiZuber::value
(
    const label& celli
) const
{
    // Historical GeN-Foam convention.
    return 1.5*physicalCd(celli);
}
