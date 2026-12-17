//- Update and limit the static pressure
const volScalarField pUnlimited("pUnlimited", p_rgh_ + rho*gh_);
p_ = max(pUnlimited, pMin_);

//- Uniform pressure change of the closed-volume correction, added to the
//  density update below
dimensionedScalar deltaPClosed("deltaPClosed", p_.dimensions(), 0);

//- Uniform shift of p to pRefValue in closed incompressible volumes
dimensionedScalar deltaPRef("deltaPRef", p_.dimensions(), 0);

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
        deltaPRef.value() = pRefValue_ - getRefCellValue(p_, pRefCell_);
        p_ += deltaPRef;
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

//- and, in the cells, from the change of p made by the pressure limit pMin.
//  Cells only: assigning p on a fixedValue patch does nothing, so the
//  difference would not be that of the limit there. Exactly zero where pMin
//  does not act
rho.primitiveFieldRef() +=
    fluid_.thermo().psi().primitiveField()
   *(
        p_.primitiveField()
      - (
            pUnlimited.primitiveField()
          + deltaPClosed.value()
          + deltaPRef.value()
        )
    );

//- Correct p_rgh for consistency with p and the updated densities
p_rgh_ = p_ - rho*gh_;
p_rgh_.correctBoundaryConditions();
