{
    volScalarField& he = thermo_.he();

    // Energy equation with joule heating term
    fvScalarMatrix EEqn
    (
        fvm::ddt(rho_, he) + fvm::div(phi_, he)
      + fvc::ddt(rho_, K_) + fvc::div(phi_, K_)
      + (
            he.name() == "e"
          ? fvc::div
            (
                fvc::absolute(phi_/fvc::interpolate(rho_), U_),
                p_,
                "div(phiv,p)"
            )
          : -dpdt_
        )
      - fvm::laplacian(turbulence_->alphaEff(), he)
     ==
        fvOptions_(rho_, he)
      + (Jc_ & Jc_)/sigma_
    );

    if (MRF_.active())
    {
        EEqn += fvc::div(MRF_.phi(), p_);
    }

    EEqn.relax();

    fvOptions_.constrain(EEqn);

    scalar EEqnRes  = EEqn.solve().max().initialResidual();
    energyResidual_ = max(energyResidual_, EEqnRes);
    residual_ = max(residual_, EEqnRes);

    fvOptions_.correct(he);

    thermo_.correct();
    
    // Correct temperature-dependent electrical conductivity
    pSigmaModel_->correct(thermo_.T());
    sigma_ = pSigmaModel_->sigma(); 
}
