Info<< "Initialize timeProfile " << type_ << endl;

if (type_ == "table")
{
    functionPtr_.reset
    (
        Function1<scalar>::New
        (
            type_,
            dict_,
            type_
        )
    );
}
else if (type_ == "fmi")
{
    initializeFMI();
}
else if (type_ == "mesh")
{
    const word cellZoneName(dict_.get<word>("regionName"));
    const word regionName(dict_.get<word>("region"));

    const dynamicFvMesh& sourceMesh(runTime_.db().parent().lookupObject<dynamicFvMesh>(regionName));

    const cellZoneMesh& cellZones(sourceMesh.cellZones());
    const labelList& cellIds(cellZones[cellZoneName]);

    for (label cellI : cellIds)
    {
        inputCellZone_.append(cellI);
    }
}
else
{
    FatalErrorInFunction
        << type_ << " is not a valid type, available types: 'table', 'fmi', or 'mesh'"
        << exit(FatalError);
}
