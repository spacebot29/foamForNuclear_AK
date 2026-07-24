#ifndef ShaverPodowskiInterfacialMomentumModel_H
#define ShaverPodowskiInterfacialMomentumModel_H

#include "interfacialMomentumModel.H"

namespace Foam
{
namespace interfacialMomentumModels
{

class ShaverPodowskiInterfacialMomentumModel
:
    public interfacialMomentumModel
{
protected:

    //- Nominal lift coefficient away from walls.
    scalar Cl0_;

    //- Numerical lower bound for bubble diameter [m].
    scalar minBubbleDiameter_;

    //- Names are explicit to avoid any phase-order ambiguity.
    word dispersedPhaseName_;
    word continuousPhaseName_;

    //- Wall-damped lift coefficient.
    volScalarField Cl_;

    //- Shaver–Podowski damping factor in [0,1].
    volScalarField wallDamping_;

    //- Dimensionless wall distance y/db.
    volScalarField yOverDb_;

public:

    //- Piecewise Shaver–Podowski damping function.
    //  Public to permit direct analytical unit testing.
    static scalar dampingFactor(const scalar eta);

    //- Evaluate the dimensional lift-force density for one state.
    //  This is the same kernel used by correct().
    static vector liftForceDensity
    (
        const scalar Cl,
        const scalar alphaD,
        const scalar rhoC,
        const vector& relativeVelocity,
        const vector& continuousVorticity
    );

    TypeName("ShaverPodowski");

    ShaverPodowskiInterfacialMomentumModel
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual
    ~ShaverPodowskiInterfacialMomentumModel()
    {}

    virtual void correct();
};

} // End namespace interfacialMomentumModels
} // End namespace Foam

#endif
