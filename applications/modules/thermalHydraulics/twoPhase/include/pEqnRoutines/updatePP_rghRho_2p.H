//- Update and limit the static pressure
p_ = max(p_rgh_ + rho_*gh_, pMin_);

//- Uniform shift of p to pRefValue in closed incompressible volumes, kept
//  out of the density update below
dimensionedScalar deltaPRef("deltaPRef", p_.dimensions(), 0);

//- Correct p_ in closed volumes, as in onePhase.
//  Done at the last corrector (or when the PISO loop has converged): done
//  at every corrector it makes the loop unstable
if
(
    p_rgh_.needReference() //- i.e. closed volume
and (pimple_.corrPISO() == pimple_.nCorrPISO() or convergedPISO)
)
{
    if (!compressible)
    {
        //- p_rgh is determined up to a constant: set p to pRefValue in
        //  pRefCell, as buoyantPimpleFoam
        deltaPRef.value() = pRefValue_ - getRefCellValue(p_, pRefCell_);
        p_ += deltaPRef;
    }
    else if (!fluid1_.Boussinesq() and !fluid2_.Boussinesq())
    {
        //- Uniform pressure change that brings the fluid mass of both
        //  fluids, with the density update of this corrector, back to the
        //  initial mass
        const volScalarField& psi1(fluid1_.thermo().psi());
        const volScalarField& psi2(fluid2_.thermo().psi());
        dimensionedScalar deltaMass
        (
            initialFluidMass_
          - fvc::domainIntegrate
            (
                alpha1*(rho1 + psi1*(p_rgh_ - p_rgh_0))
              + alpha2*(rho2 + psi2*(p_rgh_ - p_rgh_0))
            )
        );

        Info<< "Compressible relative mass defect = "
            << (deltaMass/initialFluidMass_).value() << endl;

        p_ += deltaMass/compressibility;
    }

    //- Re-limit after correction
    p_ = max(p_, pMin_);
}

//- Limit p_rgh. It includes the closed-volume mass correction
p_rgh_ = p_ - rho_*gh_;

//- Update densities from the change in p_rgh (solution, pressure limit and
//  closed-volume mass correction; not the shift to pRefValue)
rho1 += fluid1_.thermo().psi()*(p_rgh_ - p_rgh_0 - deltaPRef);
rho2 += fluid2_.thermo().psi()*(p_rgh_ - p_rgh_0 - deltaPRef);

//- Correct p_rgh for consistency with p and the updated densities
rho_ = (rho1*alpha1 + rho2*alpha2)/movingAlpha_;
p_rgh_ = p_ - rho_*gh_;
p_rgh_.correctBoundaryConditions();
