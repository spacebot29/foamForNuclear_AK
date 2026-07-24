#ifndef interfacialMomentumModel_H
#define interfacialMomentumModel_H

#include "IOdictionary.H"
#include "autoPtr.H"
#include "dictionary.H"
#include "runTimeSelectionTables.H"
#include "volFields.H"

namespace Foam
{

class FFPair;

class interfacialMomentumModel
:
    public IOdictionary
{
protected:

    word modelName_;

    const FFPair& pair_;

    const fvMesh& mesh_;

    volVectorField force_;

public:

    TypeName("interfacialMomentumModel");

    declareRunTimeSelectionTable
    (
        autoPtr,
        interfacialMomentumModel,
        interfacialMomentumModels,
        (
            const word& modelName,
            const FFPair& pair,
            const dictionary& dict
        ),
        (modelName, pair, dict)
    );

    interfacialMomentumModel
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual ~interfacialMomentumModel();

    static autoPtr<interfacialMomentumModel> New
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual void correct() = 0;

    const word& modelName() const
    {
        return modelName_;
    }

    //- Volumetric momentum-transfer force acting on fluid1
    //  due to fluid2. The equal-and-opposite contribution must be
    //  applied to fluid2 by the two-phase momentum algorithm.
    const volVectorField& forceOnFluid1() const
    {
        return force_;
    }

    //- Backward-compatible generic accessor.
    const volVectorField& force() const
    {
        return force_;
    }
};

} // End namespace Foam

#endif
