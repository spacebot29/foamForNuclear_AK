{
  // Face conductivity, shared by the potential equation and the face current,
  // so that the current is conservative also for a temperature-dependent sigma
  const surfaceScalarField sigmaf(fvc::interpolate(sigma_));

  // Non-orthogonal correction of the face current (O27): on non-orthogonal
  // meshes the correction is built from the cell current (JnonOrth_) rather
  // than from the Gauss gradient of Pot, see currentNonOrthCorrection()
  scalar limitCoeff = 1;
  const bool currentScheme =
  (
      potNonOrthScheme
      (
          "laplacian(" + sigmaf.name() + ',' + Pot_.name() + ')',
          limitCoeff
      )
   == potNonOrthCorrection::current
  );

  while (pimple_.correctNonOrthogonal())
  {
    tmp<fvScalarMatrix> tPotLaplacian(fvm::laplacian(sigmaf, Pot_));

    const bool currentCorrection =
        currentScheme && tPotLaplacian().hasFaceFluxCorrection();

    if (currentCorrection)
    {
        currentNonOrthCorrection(tPotLaplacian.ref(), sigmaf, limitCoeff);
    }

    fvScalarMatrix PotEqn
    (
        tPotLaplacian
      ==
        fvc::div(sigmaf*(UxBf_ & mesh_.Sf()))
    );

    // No equation relaxation: fvMatrix::relax() assumes a positive central
    // coefficient and would flip the sign of this Laplacian's diagonal

    // Thin walls: their wall conductances between the wall cells
    // (thinConductiveWall::manipulateMatrix)
    PotEqn.boundaryManipulate(Pot_.boundaryFieldRef());

    if (Pot_.needReference())
    {
      PotEqn.setReference(PotRefCell_, PotRefValue_);
    }

    potResidual_ = max(potResidual_, PotEqn.solve().initialResidual());

    // Thin walls: the wall-normal gradient from the wall balance of the
    // solution
    forAll(Pot_.boundaryField(), patchi)
    {
        if (isA<thinConductiveWallFvPatchField>(Pot_.boundaryField()[patchi]))
        {
            refCast<thinConductiveWallFvPatchField>
            (
                Pot_.boundaryFieldRef()[patchi]
            ).correctWallCurrent();
        }
    }

    // Face current flux J.S. Thin walls move their wall path from the faces
    // between wall cells to the wall faces: the balance of each cell, and
    // so the divergence, are unchanged
    surfaceScalarField Jflux
    (
        sigmaf*(UxBf_ & mesh_.Sf()) - PotEqn.flux()
    );

    forAll(Pot_.boundaryField(), patchi)
    {
        if (isA<thinConductiveWallFvPatchField>(Pot_.boundaryField()[patchi]))
        {
            refCast<const thinConductiveWallFvPatchField>
            (
                Pot_.boundaryField()[patchi]
            ).correctCurrentFlux(Jflux);
        }
    }

    // Note: with the current-consistent correction the initial residual of
    // the next sweep also contains the change of the (relaxed) cell current,
    // so a tightly coupled region loop may need more sweeps to converge
    if (currentCorrection)
    {
        updateJnonOrth(Jflux);
    }

    if (pimple_.finalNonOrthogonalIter())
    {
      // Face current density from the flux of the potential equation: its
      // divergence is the residual of the solve on any mesh, except in the
      // reference cell, which takes up any net current through the boundary
      Jn_ = Jflux/mesh_.magSf();
    }

    Pot_.correctBoundaryConditions();
  }
}
