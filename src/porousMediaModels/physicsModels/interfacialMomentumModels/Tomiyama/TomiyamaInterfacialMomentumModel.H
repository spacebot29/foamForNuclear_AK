#ifndef TomiyamaInterfacialMomentumModel_H
#define TomiyamaInterfacialMomentumModel_H

#include "interfacialMomentumModel.H"

namespace Foam
{
namespace interfacialMomentumModels
{

class TomiyamaInterfacialMomentumModel
:
    public interfacialMomentumModel
{
protected:

    scalar surfaceTension_;
    scalar gravityMagnitude_;
    scalar minBubbleDiameter_;

    word dispersedPhaseName_;
    word continuousPhaseName_;

    // Diagnostics
    volScalarField Eo_;
    volScalarField Eod_;
    volScalarField Cl_;

public:

    TypeName("Tomiyama");

    TomiyamaInterfacialMomentumModel
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual ~TomiyamaInterfacialMomentumModel()
    {}

    // Original Tomiyama correlation kernels.
    // Public to permit direct analytical unit testing.

    static scalar eotvosNumber
    (
        const scalar gravityMagnitude,
        const scalar rhoContinuous,
        const scalar rhoDispersed,
        const scalar bubbleDiameter,
        const scalar surfaceTension
    );

    static scalar aspectRatio
    (
        const scalar Eo
    );

    static scalar modifiedEotvos
    (
        const scalar Eo
    );

    static scalar polynomialBranch
    (
        const scalar Eod
    );

    static scalar liftCoefficient
    (
        const scalar Re,
        const scalar Eod
    );

    static vector liftForceDensity
    (
        const scalar Cl,
        const scalar alphaD,
        const scalar rhoC,
        const vector& relativeVelocity,
        const vector& continuousVorticity
    );

    virtual void correct();
};

} // End namespace interfacialMomentumModels
} // End namespace Foam

#endif
