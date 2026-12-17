//- Time-step-consistent correction of the face fluxes (ddtCorr) of the
//  cell-centred modes, for each fluid, as in onePhase (ddtCorr_1p.H) and in
//  OpenFOAM's Euler multiphase solvers (MomentumTransferPhaseSystem::
//  ddtCorrByAs): phi.oldTime - flux(U.oldTime) on the faces where the face
//  phase fraction of the fluid is at least 0.99, that is in clear fluid (no
//  structure) where that fluid is nearly alone; zero on boundaries other
//  than processor and cyclic patches, and zero with the steadyState ddt
//  scheme. pEqn_2p.H multiplies it by alpha.oldTime*rho.oldTime/deltaT (the
//  coefficient of the Euler scheme, also with other ddt schemes) and divides
//  it by the momentum diagonal as H. Without it, transient results in clear
//  fluid depend on the time step
auto ddtPhiCorr = [&]
(
    const volScalarField& alpha,
    const volScalarField& rho,
    const volVectorField& U,
    const surfaceScalarField& phi,
    const surfaceScalarField& alphaf
)
{
    const word ddtName
    (
        "ddt(" + alpha.name() + ',' + rho.name() + ',' + U.name() + ')'
    );
    const word ddtType(mesh_.ddtScheme(ddtName));

    tmp<surfaceScalarField> tcorr
    (
        scalar(ddtType != "steadyState")
       *pos0(fvc::interpolate(fvc::average(alphaf)) - 0.99)
       *(phi.oldTime() - fvc::flux(U.oldTime()))
    );

    //  Kept only on processor and plain cyclic patches, where the faces are
    //  interior faces of the domain: zero on non-coupled patches and on the
    //  AMI-type couplings
    surfaceScalarField::Boundary& corrBf = tcorr.ref().boundaryFieldRef();
    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& patch = mesh_.boundary()[patchi];
        if (!(isA<processorFvPatch>(patch) || isA<cyclicFvPatch>(patch)))
        {
            corrBf[patchi] = 0;
        }
    }

    return tcorr;
};

const surfaceScalarField ddtPhiCorr1
(
    ddtPhiCorr(alpha1, rho1, U1, phi1, alphaf1)
);
const surfaceScalarField ddtPhiCorr2
(
    ddtPhiCorr(alpha2, rho2, U2, phi2, alphaf2)
);
