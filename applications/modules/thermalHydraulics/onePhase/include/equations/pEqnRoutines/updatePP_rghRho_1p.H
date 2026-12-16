//- Update and limit the static pressure
p_ = max(p_rgh_ + rho*gh_, pMin_);

//- Uniform pressure change of the closed-volume correction, added to the
//  density update below
dimensionedScalar deltaPClosed("deltaPClosed", p_.dimensions(), 0);

//- Correct p_ in closed volumes.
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
        p_ += dimensionedScalar
        (
            "p",
            p_.dimensions(),
            pRefValue_ - getRefCellValue(p_, pRefCell_)
        );
    }
    else if (!fluid_.Boussinesq())
    {
        //- Uniform pressure change that brings the fluid mass, with the
        //  density update of this corrector, back to the initial mass
        const volScalarField& psi(fluid_.thermo().psi());
        dimensionedScalar deltaMass
        (
            initialFluidMass_
          - fvc::domainIntegrate(fluid_*(rho + psi*(p_rgh_ - p_rgh_0)))
        );

        Info<< "Compressible relative mass defect = "
        << (deltaMass.value()/initialFluidMass_).value() << endl;

        deltaPClosed = deltaMass/compressibility;
        p_ += deltaPClosed;
    }

    //- Re-limit after correction
    p_ = max(p_, pMin_);
}

//- Update densities from the change in p_rgh and the closed-volume shift
rho += fluid_.thermo().psi()*(p_rgh_ - p_rgh_0 + deltaPClosed);

//- Correct p_rgh for consistency with p and the updated densities
p_rgh_ = p_ - rho*gh_;
p_rgh_.correctBoundaryConditions();
