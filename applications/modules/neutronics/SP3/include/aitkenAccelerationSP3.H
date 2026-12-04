// Uses integralFlux0, integralFlux1, integralFlux2, aitkenIterCounter,
// aitkenIterNo and aitkenYesNo: references that
// SP3Neutronics::aitkenAcceleration() binds to the Aitken state, which
// readControls() resets at every call of correctPhysics(). The series is
// that of the integrals of the zeroth moments fluxStar<g>; an
// extrapolation scales both moments of the group by the same factor and
// rebuilds the scalar flux with the SP3 relation
// (fluxStar - 2 fluxStar2)/discFactor. Unlike the diffusion snippet it
// does not recompute the fission source: SP3 keeps the fission source of
// the start of the call during its inner iterations, and a source
// recomputed at each extrapolation changes the equations that these
// iterations solve, so that they do not converge

if (aitkenIterCounter == 0)
{
    forAll(fluxStar_, energyI)
    {
        integralFlux0[energyI] =
            (fvc::domainIntegrate(fluxStar_[energyI])).value();
    }
}
else if (aitkenIterCounter == 1)
{
    forAll(fluxStar_, energyI)
    {
        integralFlux1[energyI] =
            (fvc::domainIntegrate(fluxStar_[energyI])).value();
    }
}
else if (aitkenIterCounter == 2)
{
    aitkenYesNo = true;
    forAll(fluxStar_, energyI)
    {
        integralFlux2[energyI] =
            (fvc::domainIntegrate(fluxStar_[energyI])).value();

        if
        (
            (
                mag(integralFlux2[energyI] - integralFlux1[energyI])
                /
                max
                (
                    mag(integralFlux1[energyI] - integralFlux0[energyI]),
                    SMALL
                ) > 0.975
            )
            ||
            (
                integralFlux2[energyI] - 2*integralFlux1[energyI]
              + integralFlux0[energyI]
             == 0
            )
        )
        {
            aitkenYesNo = false;
        }
    }

    if (aitkenYesNo)
    {
        Info<< "Intra-step Aitken acceleration no: " << aitkenIterNo << endl;

        forAll(fluxStar_, energyI)
        {
            const scalar aitkenScaling =
            (
                (
                    integralFlux0[energyI]
                    - (integralFlux1[energyI] - integralFlux0[energyI])
                    * (integralFlux1[energyI] - integralFlux0[energyI])
                    / (
                        integralFlux2[energyI] - 2 * integralFlux1[energyI]
                      + integralFlux0[energyI]
                    )
                ) / integralFlux2[energyI]
            );

            fluxStar_[energyI] = fluxStar_[energyI] * aitkenScaling;

            fluxStar2_[energyI] = fluxStar2_[energyI] * aitkenScaling;

            flux_[energyI] = scalarFlux(energyI);

            integralFlux0[energyI] =
                (fvc::domainIntegrate(fluxStar_[energyI])).value();
        }

        aitkenIterNo++;

        aitkenIterCounter = 0;

        Info<< "Done" << endl;
    }
    else
    {
        Info<< "Aitken not performed because of diverging series" << endl;

        forAll(integralFlux0, energyI)
        {
            integralFlux0[energyI] = integralFlux1[energyI];
            integralFlux1[energyI] = integralFlux2[energyI];
        }

        aitkenIterCounter--;
    }
}

aitkenIterCounter++;
