surfaceScalarField alphaf(fvc::interpolate(alpha));

//- Update fluxes
fluid_.alphaPhi() = alphaf*fluid_.phi();
fluid_.alphaRhoPhi() = 
    fvc::interpolate(rho)*fluid_.alphaPhi();

this->correctContErr();

//- Check if compressible
dimensionedScalar VTot("", dimVol, gSum(mesh_.V()));
bool compressible
(
    fvc::domainIntegrate(fluid_.thermo().psi()).value()/VTot.value() >= 1e-8
);

//- Change of the fluid mass per unit uniform pressure change, used by the
//  closed-volume correction (the fluid mass is the integral of alpha*rho)
dimensionedScalar compressibility
(
    fvc::domainIntegrate(fluid_*fluid_.thermo().psi())
);
