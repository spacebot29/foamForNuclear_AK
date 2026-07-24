#include "constantForceInterfacialMomentumModel.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace interfacialMomentumModels
{
    defineTypeNameAndDebug
    (
        constantForceInterfacialMomentumModel,
        0
    );

    addToRunTimeSelectionTable
    (
        interfacialMomentumModel,
        constantForceInterfacialMomentumModel,
        interfacialMomentumModels
    );
}
}


Foam::interfacialMomentumModels::
constantForceInterfacialMomentumModel::
constantForceInterfacialMomentumModel
(
    const word& modelName,
    const FFPair& pair,
    const dictionary& dict
)
:
    interfacialMomentumModel
    (
        modelName,
        pair,
        dict
    ),

    value_
    (
        dict.lookupOrDefault<vector>
        (
            "force",
            Zero
        )
    ),

    cellZoneName_
    (
        dict.lookupOrDefault<word>
        (
            "cellZone",
            word::null
        )
    ),

    cellZoneID_(-1)
{
    if (cellZoneName_.size())
    {
        cellZoneID_ =
            force_.mesh().cellZones().findZoneID
            (
                cellZoneName_
            );

        if (cellZoneID_ < 0)
        {
            FatalIOErrorInFunction(dict)
                << "Unknown cellZone "
                << cellZoneName_ << nl
                << "Available cellZones: "
                << force_.mesh().cellZones().names()
                << exit(FatalIOError);
        }
    }
}


void
Foam::interfacialMomentumModels::
constantForceInterfacialMomentumModel::correct()
{
    force_ =
        dimensionedVector
        (
            "zero",
            force_.dimensions(),
            Zero
        );

    if (cellZoneID_ < 0)
    {
        force_ =
            dimensionedVector
            (
                "constantForce",
                force_.dimensions(),
                value_
            );
    }
    else
    {
        const cellZone& zone
        (
            force_.mesh().cellZones()[cellZoneID_]
        );

        forAll(zone, localI)
        {
            force_[zone[localI]] = value_;
        }
    }

    force_.correctBoundaryConditions();
}
