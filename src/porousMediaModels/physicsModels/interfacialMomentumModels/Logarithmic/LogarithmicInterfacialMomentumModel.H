#ifndef LogarithmicInterfacialMomentumModel_H
#define LogarithmicInterfacialMomentumModel_H

#include "interfacialMomentumModel.H"
#include "Switch.H"

namespace Foam
{
namespace interfacialMomentumModels
{

class LogarithmicInterfacialMomentumModel
:
    public interfacialMomentumModel
{
protected:

    //- Calibration coefficient for the isotropic turbulent diffusivity.
    scalar calibrationConstant_;

    //- Turbulent Prandtl/Schmidt number for volume fraction.
    scalar prandtlNumber_;

    //- Lower bound used in logarithmic volume fractions.
    scalar residualAlpha_;

    //- Numerical lower bound on bubble diameter [m].
    scalar minBubbleDiameter_;

    //- logarithmic options. The default false paths are implemented here.
    Switch useVolumeFractionSmoothing_;
    Switch useTensorialDiffusivity_;

    word dispersedPhaseName_;
    word continuousPhaseName_;

    //- Isotropic turbulent diffusivity D_TD [m2/s].
    volScalarField DTD_;

    //- logarithmic linearized drag coefficient A_D [kg/m3/s].
    volScalarField AD_;

    //- Gradients of regularized logarithmic phase fractions [1/m].
    volVectorField gradLogAlphaD_;
    volVectorField gradLogAlphaC_;

    //- Turbulent-dispersion drift velocity [m/s].
    volVectorField vTD_;

public:

    TypeName("logarithmic");

    LogarithmicInterfacialMomentumModel
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual ~LogarithmicInterfacialMomentumModel()
    {}

    //- logarithmic isotropic diffusivity kernel.
    static scalar isotropicDiffusivity
    (
        const scalar calibrationConstant,
        const scalar nutContinuous,
        const scalar prandtlNumber
    );

    //- Linearized drag coefficient for spherical area density:
    //
    //  A_D =
    //      3/4 Cd rho_c |Ur| alpha_d / d_b
    //
    //  with Cd|Ur|/d_b = CdRe nu_c/d_b^2.
    static scalar linearizedDragCoefficient
    (
        const scalar CdRe,
        const scalar nuContinuous,
        const scalar bubbleDiameter,
        const scalar rhoContinuous,
        const scalar alphaDispersed
    );

    //- logarithmic logarithmic drift velocity.
    static vector driftVelocity
    (
        const scalar diffusivity,
        const vector& gradLogAlphaDispersed,
        const vector& gradLogAlphaContinuous
    );

    //- Force acting on the continuous phase.
    static vector forceOnContinuous
    (
        const scalar linearizedDragCoefficient,
        const vector& driftVelocity
    );

    //- Isotropic turbulent diffusivity used by logarithmic.
    const volScalarField& turbulentDiffusivity() const
    {
        return DTD_;
    }

    //- Linearized drag coefficient used by logarithmic.
    const volScalarField&
    linearizedDragCoefficientField() const
    {
        return AD_;
    }

    virtual void correct();
};

} // End namespace interfacialMomentumModels
} // End namespace Foam

#endif
