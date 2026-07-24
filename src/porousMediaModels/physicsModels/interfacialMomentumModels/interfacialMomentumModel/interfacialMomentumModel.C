#include "interfacialMomentumModel.H"
#include "FFPair.H"
#include "zeroGradientFvPatchFields.H"

namespace Foam
{
    defineTypeNameAndDebug(interfacialMomentumModel, 0);

    defineRunTimeSelectionTable
    (
        interfacialMomentumModel,
        interfacialMomentumModels
    );
}


Foam::interfacialMomentumModel::interfacialMomentumModel
(
    const word& modelName,
    const FFPair& pair,
    const dictionary& dict
)
:
    IOdictionary
    (
        IOobject
        (
            IOobject::groupName
            (
                "interfacialMomentumModel",
                modelName
            ),
            pair.mesh().time().constant(),
            pair.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        dict
    ),

    modelName_(modelName),

    pair_(pair),

    mesh_(pair.mesh()),

    force_
    (
        IOobject
        (
            IOobject::groupName("M", modelName),
            mesh_.time().timeName(),
            mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh_,
        dimensionedVector
        (
            "zero",
            dimForce/dimVolume,
            Zero
        ),
        zeroGradientFvPatchVectorField::typeName
    )
{}


Foam::interfacialMomentumModel::~interfacialMomentumModel()
{}
