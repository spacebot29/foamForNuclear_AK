{
  // The face current density Jn_ is set in PotEqn.H from the potential flux
  // (Siriano et al. 2024 eq. (6))

  // Quantified divergence error
  divJ_ = fvc::div(Jn_ * mag(mesh_.Sf()));

  // Reconstructed cell-center current density
  Jc_ = fvc::reconstruct(Jn_ * mesh_.magSf());
}
