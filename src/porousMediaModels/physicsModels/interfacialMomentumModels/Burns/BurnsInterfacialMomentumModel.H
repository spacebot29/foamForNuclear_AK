#ifndef BurnsInterfacialMomentumModel_H
#define BurnsInterfacialMomentumModel_H

#include "interfacialMomentumModel.H"

namespace Foam
{
namespace interfacialMomentumModels
{

class BurnsInterfacialMomentumModel
:
    public interfacialMomentumModel
{
protected:

    //- Turbulent Schmidt number.
    scalar sigma_;

    //- Residual phase fraction used in the Burns limiter.
    scalar residualAlpha_;

    //- Lower bound on dispersed-phase diameter [m].
    scalar minBubbleDiameter_;

    word dispersedPhaseName_;
    word continuousPhaseName_;

    //- Burns turbulent-dispersion coefficient [Pa].
    volScalarField D_;

    //- Dispersed-phase volume-fraction gradient [1/m].
    volVectorField gradAlphaD_;

public:

    TypeName("Burns");

    BurnsInterfacialMomentumModel
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual ~BurnsInterfacialMomentumModel()
    {}

    //- Convert the GeN-Foam FF drag-factor convention to CdRe.
    static scalar CdReFromDragFactor
    (
        const scalar dragFactor,
        const scalar Re
    );

    //- Scalar Burns coefficient kernel.
    static scalar diffusivity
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
    );

    //- Force exerted on the continuous phase.
    static vector forceOnContinuous
    (
        const scalar diffusivity,
        const vector& gradAlphaD
    );

    virtual void correct();
};

} // End namespace interfacialMomentumModels
} // End namespace Foam

#endif
