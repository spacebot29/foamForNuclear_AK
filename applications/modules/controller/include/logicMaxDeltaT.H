
scalar newDeltaT = mesh_.time().controlDict().lookupOrDefault<scalar>("maxDeltaT", GREAT);

if (mesh_.time().value() > mesh_.time().controlDict().get<scalar>("deltaT"))
{
    scalar maxLogicVariation =
        mesh_.time().controlDict().lookupOrDefault<scalar>
        (
            "maxLogicVariation",
            0.025
        );

    scalar logicVariation = mag((outputValue_ - oldOutputValue_) / (oldOutputValue_ + SMALL));

    scalar maxDeltaTFact = mag(maxLogicVariation / (logicVariation + SMALL));

    scalar deltaTFact = min
    (
        min(maxDeltaTFact, 1.0 + 0.1*maxDeltaTFact),
        1.2
    );

    newDeltaT = min(deltaTFact * runTime().deltaTValue(), newDeltaT);
}
