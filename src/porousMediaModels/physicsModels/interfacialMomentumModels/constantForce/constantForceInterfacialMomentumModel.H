#ifndef constantForceInterfacialMomentumModel_H
#define constantForceInterfacialMomentumModel_H

#include "interfacialMomentumModel.H"

namespace Foam
{
namespace interfacialMomentumModels
{

class constantForceInterfacialMomentumModel
:
    public interfacialMomentumModel
{
protected:

    //- Constant volumetric force acting on fluid1 [N/m3].
    vector value_;

    //- Optional cellZone in which the force is applied.
    //  An empty name applies the force throughout the mesh.
    word cellZoneName_;

    //- Cached cellZone index, or -1 for the complete mesh.
    label cellZoneID_;

public:

    TypeName("constantForce");

    constantForceInterfacialMomentumModel
    (
        const word& modelName,
        const FFPair& pair,
        const dictionary& dict
    );

    virtual ~constantForceInterfacialMomentumModel()
    {}

    virtual void correct();
};

} // End namespace interfacialMomentumModels
} // End namespace Foam

#endif
