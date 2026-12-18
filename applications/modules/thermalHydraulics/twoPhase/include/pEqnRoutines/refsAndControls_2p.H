surfaceScalarField& phi1(fluid1_.phi());
surfaceScalarField& phi2(fluid2_.phi());
phi1.storePrevIter();
phi2.storePrevIter();
dimensionedScalar residualAlpha1(fluid1_.residualAlpha());
dimensionedScalar residualAlpha2(fluid2_.residualAlpha());

autoPtr<surfaceScalarField> alphaf1Ptr;
autoPtr<surfaceScalarField> alphaf2Ptr;
if (alphaEqnsSolver_ == alphaEqnsSolver::implicitUpwind)
{
    upwind<scalar> upwindScheme(mesh_, phi_);
    alphaf1Ptr.reset(new surfaceScalarField(upwindScheme.interpolate(alpha1)));
    alphaf2Ptr.reset(new surfaceScalarField(upwindScheme.interpolate(alpha2)));
}
else
{
    alphaf1Ptr.reset(new surfaceScalarField(fvc::interpolate(alpha1)));
    alphaf2Ptr.reset(new surfaceScalarField(fvc::interpolate(alpha2)));
}
surfaceScalarField& alphaf1(alphaf1Ptr());
surfaceScalarField& alphaf2(alphaf2Ptr());
surfaceScalarField movingAlphaf(alphaf1+alphaf2);

bool noPartialElimination
(
    partialEliminationMode_ == partialEliminationMode::none
);
bool explicitPartialElimination
(
    partialEliminationMode_ == partialEliminationMode::legacy
);
bool implicitPartialElimination
(
    partialEliminationMode_ == partialEliminationMode::implicit
);

//- Closed volumes (solveP_rgh_2p.H, updatePP_rghRho_2p.H): compressibility
//  is the change of the fluid mass, the integral of alpha1*rho1 +
//  alpha2*rho2, per unit uniform pressure change. The fluids are
//  compressible if its mean over the domain is at least 1e-8 s2/m2, as in
//  onePhase; it is weighted by the phase fractions, since a fluid that is
//  absent does not change the mass
dimensionedScalar compressibility
(
    fvc::domainIntegrate
    (
        alpha1*fluid1_.thermo().psi() + alpha2*fluid2_.thermo().psi()
    )
);
bool compressible
(
    compressibility.value()/gSum(mesh_.V()) >= 1e-8
);
