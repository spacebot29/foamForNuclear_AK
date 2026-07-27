#ifndef LubchenkoInterfacialMomentumModel_H
#define LubchenkoInterfacialMomentumModel_H

#include "interfacialMomentumModel.H"

namespace Foam
{
namespace interfacialMomentumModels
{

class LogarithmicInterfacialMomentumModel;

class LubchenkoInterfacialMomentumModel
:
    public interfacialMomentumModel
{
protected:

    word dispersedPhaseName_;
    word continuousPhaseName_;

    //- Numerical phase-fraction lower bound inherited from
    //  the continuous phase. This is not a model coefficient.
    scalar residualAlpha_;

    //- Machine-protection diameter floor. This is not a model
    //  coefficient.
    scalar minBubbleDiameter_;

    //- logarithmic model supplying DTD and AD.
    const LogarithmicInterfacialMomentumModel*
        logarithmicModelPtr_;

    //- y/db.
    volScalarField yOverDb_;

    //- (db-2y)/(y(db-y)) [1/m].
    volScalarField geometricFactor_;

    //- One where Lubchenko is active, zero elsewhere.
    volScalarField activeMask_;

    //- Unit normal pointing away from the nearest wall and
    //  into the fluid domain.
    volVectorField wallNormalAway_;

    //- Lubchenko wall-normal drift velocity.
    volVectorField wallDriftVelocity_;

public:

    TypeName("Lubchenko");

    LubchenkoInterfacialMomentumModel
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual ~LubchenkoInterfacialMomentumModel()
    {}

    virtual void correct();
};

} // End namespace interfacialMomentumModels
} // End namespace Foam

#endif
