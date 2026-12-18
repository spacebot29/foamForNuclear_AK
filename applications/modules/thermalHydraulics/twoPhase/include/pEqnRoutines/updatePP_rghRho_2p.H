//- Update and limit the static pressure
p_ = max(p_rgh_ + rho_*gh_, pMin_);

//- Uniform shift of p to pRefValue in closed incompressible volumes, kept
//  out of the density update below
dimensionedScalar deltaPRef("deltaPRef", p_.dimensions(), 0);

//- Correct p_ in closed volumes with incompressible fluids: p_rgh is
//  determined up to a constant, and p is set to pRefValue in pRefCell, as in
//  buoyantPimpleFoam and the Foundation's multiphaseEuler. Done at the last
//  corrector (or when the PISO loop has converged): done at every corrector
//  it makes the loop unstable. With compressible fluids the pressure
//  equation keeps the mass through its compressibility terms, and the
//  reference holds the current p_rgh in pRefCell (solveP_rgh_2p.H); no
//  uniform mass correction is applied, as in multiphaseEuler: with an
//  incompressible liquid, the correction of onePhase would turn the volume
//  errors of the liquid into pressure changes of the vapour
if
(
    p_rgh_.needReference() //- i.e. closed volume
and !compressible
and (pimple_.corrPISO() == pimple_.nCorrPISO() or convergedPISO)
)
{
    deltaPRef.value() = pRefValue_ - getRefCellValue(p_, pRefCell_);
    p_ += deltaPRef;

    //- Re-limit after correction
    p_ = max(p_, pMin_);
}

//- Limit p_rgh
p_rgh_ = p_ - rho_*gh_;

//- Update densities from the change in p_rgh (solution and pressure limit;
//  not the shift to pRefValue)
rho1 += fluid1_.thermo().psi()*(p_rgh_ - p_rgh_0 - deltaPRef);
rho2 += fluid2_.thermo().psi()*(p_rgh_ - p_rgh_0 - deltaPRef);

//- Correct p_rgh for consistency with p and the updated densities
rho_ = (rho1*alpha1 + rho2*alpha2)/movingAlpha_;
p_rgh_ = p_ - rho_*gh_;
p_rgh_.correctBoundaryConditions();
