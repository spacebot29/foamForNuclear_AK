{
    Info<< "Accelerating neutronic solution: integral predictor" << endl;

    // The balance is that of the scalar fluxes
    // phi = (fluxStar - 2 fluxStar2)/discFactor: the zeroth-moment
    // equation written for them (its time and removal terms in fluxStar
    // and fluxStar2 combine into those of phi)
    oneGroupFlux_ *= 0.0;
    forAll(fluxStar_, energyI)
    {
        oneGroupFlux_ += scalarFlux(energyI);
    }
    dimensionedScalar integralFlux = fvc::domainIntegrate(oneGroupFlux_);

    volScalarField oneGroupFluxOld("",oneGroupFlux_);
    oneGroupFluxOld *= 0.0;
    forAll(fluxStar_, energyI)
    {
        oneGroupFluxOld +=
            (fluxStar_[energyI].oldTime() - fluxStar2_[energyI].oldTime()*2.0)
           /discFactor[energyI];
    }

    dimensionedScalar integralFluxOld = fvc::domainIntegrate(oneGroupFluxOld);

    dimensionedScalar temporalTermInt("",(dimless/dimTime),scalar(0.0));
    dimensionedScalar temporalTerm("",(dimless/dimLength),scalar(0.0));

    dimensionedScalar leakageTermInt("",(dimless/dimTime),scalar(0.0));
    dimensionedScalar leakageTerm("",(dimless/dimLength),scalar(0.0));

    dimensionedScalar removalTermInt("",(dimless/dimTime),scalar(0.0));
    dimensionedScalar removalTerm("",(dimless/dimLength),scalar(0.0));

    dimensionedScalar sourceTermInt("",(dimless/dimTime),scalar(0.0));
    dimensionedScalar sourceTerm("",(dimless/dimLength),scalar(0.0));

    dimensionedScalar scatteringSourceTermInt
    (
        "",
        (dimless/dimTime),
        scalar(0.0)
    );
    dimensionedScalar scatteringSourceTerm
    (
        "",
        (dimless/dimLength),
        scalar(0.0)
    );

    for(label energyI=0; energyI<xs_.energyGroups() ; energyI++)
    {
        // The albedoSP3 patches of the zeroth moment give fvc::laplacian
        // the gradient of the solve, which reads D and the second moment
        setAlbedoFields(energyI);

        const tmp<volScalarField> tphi(scalarFlux(energyI));

        temporalTermInt +=
            fvc::domainIntegrate
            (
                IV[energyI]*tphi()/mesh_.time().deltaT()
            );

        leakageTermInt +=
            fvc::domainIntegrate
            (
                fvc::laplacian
                (
                    D[energyI]/discFactor[energyI],
                    fluxStar_[energyI]
                )
            );

        removalTermInt +=
            fvc::domainIntegrate
            (
                sigmaRemoval[energyI]*tphi()
            );

        updateScatteringSource(energyI);
        scatteringSourceTermInt += fvc::domainIntegrate(scatteringSourceExtra_);
    }

    sourceTermInt = fvc::domainIntegrate(neutroSource_/keff_*(1.0-BetaTot));

    dimensionedScalar precursorTermInt =
        fvc::domainIntegrate(delayedNeutroSource_);

    temporalTerm = temporalTermInt/integralFlux;

    leakageTerm = leakageTermInt/integralFlux;

    removalTerm = removalTermInt/integralFlux;

    sourceTerm = sourceTermInt/integralFlux;

    scatteringSourceTerm = scatteringSourceTermInt/integralFlux;

    dimensionedScalar precursorTerm = precursorTermInt;

    Info<< "Predict new integral flux " << endl;
    dimensionedScalar newIntegralFlux =
        (precursorTerm + integralFluxOld*temporalTerm)
       /(
            temporalTerm-leakageTerm+removalTerm-sourceTerm
           -scatteringSourceTerm
        );

    Info<< "Old integral flux: " << integralFlux.value() << endl;
    Info<< "New predicted integral flux: " << newIntegralFlux.value() << endl;

    Info<< "Reconstruct fluxes " << endl;
    forAll(fluxStar_, energyI)
    {
        // Both moments of the current iterate, whose scalar fluxes
        // integrate to integralFlux, scaled to the predicted integral
        // (integralFluxOld, the integral at the previous time step, is
        // equal to integralFlux only at the first call of a time step)
        fluxStar_[energyI] *= newIntegralFlux/integralFlux;
        fluxStar2_[energyI] *= newIntegralFlux/integralFlux;

        // Boundary values with the parameters of the solve: the albedoSP3
        // patches of the zeroth moment read D and the second moment, those
        // of the second moment 1/(3 Sigma_t) and the zeroth moment
        setAlbedoFields(energyI);
        fluxStar_[energyI].correctBoundaryConditions();

        // The second-moment parameters divide by Sigma_t: stop where it
        // is 0 (void) with the message of the solve, which runs after
        // the predictor
        const tmp<volScalarField> tsigmaTotal
        (
            sigmaRemoval[energyI]+sigmaFromTo[energyI][energyI]
        );
        checkTotalCrossSection(energyI, tsigmaTotal());
        setSecondMomentAlbedoFields(energyI, tsigmaTotal());
        fluxStar2_[energyI].correctBoundaryConditions();

        // Scalar flux with the SP3 relation, boundary values included
        // (its patches are not evaluated, as in solveGroups())
        flux_[energyI] = scalarFlux(energyI);
    }

    updateFissionSource();
}
