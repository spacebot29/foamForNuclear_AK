// Extract all unique field inputs and outputs
wordList inputFieldNames(0);
wordList outputFieldNames(0);

forAll(logicBlocks_, blockI)
{
    // MISO
    if (logicBlocks_[blockI].getIsMultipleInputs())
    {
        const wordList inputFields(logicBlocks_[blockI].getInputFields());

        forAll(inputFields, inputI)
        {
            if (!inputFieldNames.found(inputFields[inputI]))
            {
                inputFieldNames.append(inputFields[inputI]);
            }
        }
    }
    // SISO
    else
    {
        const word inputField(logicBlocks_[blockI].getInputField());

        if (!inputFieldNames.found(inputField))
        {
            inputFieldNames.append(inputField);
        }
    }

    const word outputField(logicBlocks_[blockI].getOutputField());
    if (!outputFieldNames.found(outputField))
    {
        outputFieldNames.append(outputField);
    }
}

inputFields_.setSize(inputFieldNames.size());
outputFields_.setSize(outputFieldNames.size());


// Initialize fields
forAll(inputFieldNames, inputI)
{
    inputFields_.set
    (
        inputI,
        new volScalarField
        (
            IOobject
            (
                inputFieldNames[inputI],
                mesh_.time().timeName(),
                mesh_,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh_,
            dimensionedScalar("", dimless, 0),
            zeroGradientFvPatchVectorField::typeName
        )
    );
}

forAll(outputFieldNames, outputI)
{
    outputFields_.set
    (
        outputI,
        new volScalarField
        (
            IOobject
            (
                outputFieldNames[outputI],
                mesh_.time().timeName(),
                mesh_,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh_,
            dimensionedScalar("", dimless, 0),
            zeroGradientFvPatchVectorField::typeName
        )
    );
}
