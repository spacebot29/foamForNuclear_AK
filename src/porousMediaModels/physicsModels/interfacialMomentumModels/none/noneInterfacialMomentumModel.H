#ifndef noneInterfacialMomentumModel_H
#define noneInterfacialMomentumModel_H

#include "interfacialMomentumModel.H"

namespace Foam
{
namespace interfacialMomentumModels
{

class noneInterfacialMomentumModel
:
    public interfacialMomentumModel
{
public:

    TypeName("none");

    noneInterfacialMomentumModel
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual ~noneInterfacialMomentumModel()
    {}

    virtual void correct();
};

} // End namespace interfacialMomentumModels
} // End namespace Foam

#endif
