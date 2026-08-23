#ifndef constantLiftInterfacialMomentumModel_H
#define constantLiftInterfacialMomentumModel_H

#include "interfacialMomentumModel.H"

namespace Foam
{
namespace interfacialMomentumModels
{

class constantLiftInterfacialMomentumModel
:
    public interfacialMomentumModel
{
protected:

    //- User-specified constant dimensionless lift coefficient.
    scalar Cl0_;

    //- Explicit phase names avoid phase-order ambiguity.
    word dispersedPhaseName_;
    word continuousPhaseName_;

    //- Actual lift coefficient field, written for diagnostics.
    volScalarField Cl_;

public:

    TypeName("constantLift");

    constantLiftInterfacialMomentumModel
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual ~constantLiftInterfacialMomentumModel()
    {}

    //- Dimensional lift-force density kernel [N/m3].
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
