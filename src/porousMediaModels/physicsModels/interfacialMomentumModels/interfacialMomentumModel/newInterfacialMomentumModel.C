#include "interfacialMomentumModel.H"
#include "FFPair.H"


Foam::autoPtr<Foam::interfacialMomentumModel>
Foam::interfacialMomentumModel::New
(
    const word& modelName,
    const FFPair& pair,
    const dictionary& dict
)
{
    const word modelType(dict.get<word>("type"));

    Info<< "Selecting interfacialMomentumModel "
        << modelName
        << ": "
        << modelType
        << endl;

    auto* ctorPtr =
        interfacialMomentumModelsConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalErrorInFunction
            << "Unknown interfacialMomentumModel type "
            << modelType
            << nl << nl
            << "Valid interfacialMomentumModel types are:"
            << nl
            << interfacialMomentumModelsConstructorTablePtr_
                ->sortedToc()
            << exit(FatalError);
    }

    return autoPtr<interfacialMomentumModel>
    (
        ctorPtr(modelName, pair, dict)
    );
}
