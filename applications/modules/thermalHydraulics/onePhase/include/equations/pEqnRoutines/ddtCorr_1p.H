//- Time-step-consistent correction of the face flux (ddtCorr), as in
//  OpenFOAM's Euler multiphase solvers (MomentumTransferPhaseSystem::
//  ddtCorrByAs): added to the flux of HbyA where the face fluid fraction is
//  above 0.99, that is in clear fluid, not in porous zones; zero on
//  boundaries other than processor and cyclic patches. Without it, transient
//  results in clear fluid depend on the time step. Not applied with the
//  steadyState ddt scheme, where the momentum diagonal has no time term.
{
    const word ddtName
    (
        "ddt(" + alpha.name() + ',' + rho.name() + ',' + U.name() + ')'
    );
    const word ddtType(mesh_.ddtScheme(ddtName));

    if (ddtType != "steadyState")
    {
        surfaceScalarField phiCorrCoeff
        (
            pos0(fvc::interpolate(fvc::average(alphaf)) - 0.99)
        );

        surfaceScalarField::Boundary& phiCorrCoeffBf =
            phiCorrCoeff.boundaryFieldRef();

        //  Kept only on processor and plain cyclic patches, where the
        //  faces are interior faces of the domain: zero on non-coupled
        //  patches and on the AMI-type couplings (cyclicAMI and the
        //  discontinuousCyclicAMI pipe junctions, where U is discontinuous
        //  by design)
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& patch = mesh_.boundary()[patchi];
            if (!(isA<processorFvPatch>(patch) || isA<cyclicFvPatch>(patch)))
            {
                phiCorrCoeffBf[patchi] = 0;
            }
        }

        fluxHbyA +=
            phiCorrCoeff
           *(fluid_.phi().oldTime() - fvc::flux(U.oldTime()))
           *fvc::interpolate(alpha.oldTime()*rho.oldTime()*rAU)
           /mesh_.time().deltaT();
    }
}
