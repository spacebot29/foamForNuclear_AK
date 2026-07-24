#include "noneInterfacialMomentumModel.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace interfacialMomentumModels
{
    defineTypeNameAndDebug
    (
        noneInterfacialMomentumModel,
        0
    );

    addToRunTimeSelectionTable
    (
        interfacialMomentumModel,
        noneInterfacialMomentumModel,
        interfacialMomentumModels
    );
}
}


Foam::interfacialMomentumModels::
noneInterfacialMomentumModel::
noneInterfacialMomentumModel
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
    )
{}


void
Foam::interfacialMomentumModels::
noneInterfacialMomentumModel::correct()
{
    force_ =
        dimensionedVector
        (
            "zero",
            force_.dimensions(),
            Zero
        );

    force_.correctBoundaryConditions();
}
