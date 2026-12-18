fvScalarMatrix pEqnIncomp
(
    fvc::div(phiHbyA)
-   fvm::laplacian(rAUf, p_rgh_)
);

fvScalarMatrix pEqn(pEqnComp1() + pEqnComp2() + pEqnIncomp);

//- In closed volumes with compressible fluids the matrix is not singular:
//  the reference holds p_rgh at its current value in pRefCell, so that it
//  adds no mass
pEqn.setReference
(
    pRefCell_,
    compressible ? getRefCellValue(p_rgh_, pRefCell_) : pRefValue_,
    forcePRef_
);

pEqn.relax();

solverPerformance pPerf =
(
    pEqn.solve
    (
        mesh_.solver(p_rgh_.select(pimple_.finalInnerIter()))
    )
);

bool converged =
( 
    pPerf.max().nIterations() == 0
);

residual_ = max(residual_, pPerf.max().initialResidual());

if (pimple_.corrNonOrtho() == 1)
    convergedPISO = converged;

pimple_.updateFirstPISOPrevPIMPLE();
