// cell-center lorentz force reconstruction, Siriano et al. 2024 eq. (5).
// The operands of ^ are references (cref()): with a temporary operand,
// OpenFOAM's operator^ writes the product into that operand, which its
// __restrict__ loops do not allow; GCC 13 at -O3 then gives wrong forces
lorentz_ = (
        -1 * fvc::surfaceIntegrate(Jn_ * (fvc::interpolate(B0_).cref() ^ (fvc::interpolate(mesh_.C()) * mag(mesh_.Sf())).cref()))
        - (mesh_.C() ^ fvc::surfaceIntegrate(Jn_ * fvc::interpolate(B0_) * mag(mesh_.Sf())).cref())
        );

MRF_.correctBoundaryVelocity(U_);

// Momentum Eq. with semi-implicit lorentz term
tmp<fvVectorMatrix> tUEqn
(
    fvm::ddt(rho_, U_) + fvm::div(phi_, U_)
  + MRF_.DDt(rho_, U_)
  + turbulence_->divDevRhoReff(U_)
  + fvm::Sp(sigma_ * (B0_ & B0_),U_)
 ==
    fvOptions_(rho_, U_)
    + lorentz_
    + sigma_ * (B0_ & B0_) * U_
);


fvVectorMatrix& UEqn = tUEqn.ref();

UEqn.relax();

fvOptions_.constrain(UEqn);

if (pimple_.momentumPredictor())
{
    solve
    (
        UEqn
      ==
        fvc::reconstruct
        (
            (
              - ghf_*fvc::snGrad(rho_)
              - fvc::snGrad(p_rgh_)
            )*mesh_.magSf()
        )
    );

    fvOptions_.correct(U_);
    K_ = 0.5*magSqr(U_);
}
