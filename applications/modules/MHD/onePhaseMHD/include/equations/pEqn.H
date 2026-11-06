dimensionedScalar compressibility = fvc::domainIntegrate(thermo_.psi());
bool compressible = (compressibility.value() > SMALL);

if (!pimple_.SIMPLErho())
{
    rho_ = thermo_.rho();
}

const volScalarField psip0(thermo_.psi()*p_);

volScalarField rAU(1.0/UEqn.A());
surfaceScalarField rhorAUf("rhorAUf", fvc::interpolate(rho_*rAU));
volVectorField HbyA(constrainHbyA(rAU*UEqn.H(), U_, p_));

surfaceScalarField phig(-rhorAUf*ghf_*fvc::snGrad(rho_)*mesh_.magSf());

if (pimple_.nCorrPISO() <= 1)
{
    tUEqn.clear();
}

surfaceScalarField phiHbyA
(
    "phiHbyA",
    (
        fvc::flux(rho_*HbyA)
      + MRF_.zeroFilter(rhorAUf*fvc::ddtCorr(rho_, U_, phi_))
    )
  + phig
);

fvc::makeRelative(phiHbyA, rho_, U_);
MRF_.makeRelative(fvc::interpolate(rho_), phiHbyA);

constrainPressure(p_rgh_, rho_, U_, phiHbyA, rhorAUf, MRF_);


fvScalarMatrix p_rghDDtEqn
(
    fvc::ddt(rho_) + thermo_.psi()*correction(fvm::ddt(p_rgh_))
    + fvc::div(phiHbyA)
    ==
    fvOptions_(thermo_.psi(), p_rgh_, rho_.name())
);

while (pimple_.correctNonOrthogonal())
{
    fvScalarMatrix p_rghEqn(p_rghDDtEqn - fvm::laplacian(rhorAUf, p_rgh_));

    p_rghEqn.setReference
    (
        pRefCell_, 
        pRefValue_
    );
    
    solverPerformance pPerf = 
    (
        p_rghEqn.solve(p_rgh_.select(pimple_.finalInnerIter()))
    );
    residual_ = max(residual_, pPerf.max().initialResidual());

    if (pimple_.finalNonOrthogonalIter())
    {
        phi_ = phiHbyA + p_rghEqn.flux();
        p_rgh_.relax();

        U_ = HbyA + rAU*fvc::reconstruct((phig + p_rghEqn.flux())/rhorAUf);
        U_.correctBoundaryConditions();
        fvOptions_.correct(U_);
        K_ = 0.5*magSqr(U_);      
    }
}

// References as operands of ^ (see UEqn.H)
UxBf_ = fvc::interpolate(U_).cref() ^ fvc::interpolate(B0_).cref();

p_ = p_rgh_ + rho_*gh_;

pressureControl_.limit(p_);

if (p_rgh_.needReference())
{
    if (!compressible)
    {
        p_ += dimensionedScalar
        (
            "p",
            p_.dimensions(),
            pRefValue_ - getRefCellValue(p_, pRefCell_)
        );
    }
    else
    {
        p_ += (initialMass_ - fvc::domainIntegrate(thermo_.psi()*p_))
            /compressibility;
        thermo_.correctRho(thermo_.psi()*p_ - psip0, rhoMin_, rhoMax_);
        rho_ = thermo_.rho();
        p_rgh_ = p_ - rho_*gh_;
        p_rgh_.correctBoundaryConditions();
    }
}
else
{
    thermo_.correctRho(thermo_.psi()*p_ - psip0, rhoMin_, rhoMax_);
}
#include "rhoEqn.H"
printContErr();

rho_ = thermo_.rho();
rho_.correctBoundaryConditions();

if (thermo_.dpdt())
{
    dpdt_ = fvc::ddt(p_);

    if (mesh_.moving())
    {
        dpdt_ -= fvc::div(fvc::meshPhi(rho_, U_), p_);
    }
}


