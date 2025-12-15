import foamForNuclear as ffn
from foamForNuclear.solvers.thermal_hydraulics import ThermalHydraulicsSolver

def configure_numerics(solver: ThermalHydraulicsSolver):
    #==============================================================================*
    # Numerics
    #==============================================================================*

    # fvSchemes
    solver.fvSchemes.laplacianSchemes['default'] = "Gauss linear uncorrected"
    solver.fvSchemes.divSchemes['default'] = "none"
    solver.fvSchemes.divSchemes['div(phi,alpha)'] = "Gauss vanLeer"
    solver.fvSchemes.divSchemes['div(phir,alpha)'] = "Gauss vanLeer"
    solver.fvSchemes.divSchemes['div\(phi.*,U.*\)'] = "Gauss upwind"
    solver.fvSchemes.divSchemes['div(alphaRhoPhi,U)'] = "Gauss upwind"
    solver.fvSchemes.divSchemes['div(alphaRhoPhiNu,U)'] = "Gauss linear"
    solver.fvSchemes.divSchemes['div(alphaRhoPhi,K)'] = "Gauss upwind"
    solver.fvSchemes.divSchemes['div\(alphaRhoPhi.*,(h|e).*\)'] = "Gauss upwind"

    # fvSolution
    thSolution = ffn.numerics.fvSolution()
    thSolution.append('"p_rgh.*"', ffn.numerics.fvSolutionSolver(
        solver='GAMG',
        smoother='DIC',
        tolerance=1e-6,
        relTol=0
    ))
    smoothSolver = ffn.numerics.fvSolutionSolver(
        solver='smoothSolver',
        smoother='symGaussSeidel',
        tolerance=1e-6,
        relTol=0,
        minIter=1
    )
    thSolution.append('"e.*"', smoothSolver)
    thSolution.append('"h.*"', smoothSolver)
    thSolution.append('alpha', ffn.numerics.fvSolutionSolver(
        solver='MULES',
        adjustSubCycles=True,
        alphaMaxCo=0.25
    ))
    thSolution.append('".*"', ffn.numerics.fvSolutionSolver(
        solver='PBiCGStab',
        preconditioner='diagonal',
        tolerance=1e-6,
        relTol=0.001
    ))

    solver.fvSolution = thSolution

    # Pimple Control
    solver.pimpleOptions.nCorrectors = 12
    solver.pimpleOptions.nOuterCorrectors = 24
    solver.pimpleOptions.partialEliminationMode = "implicit"
    solver.pimpleOptions.momentumMode = "faceCentered"
    solver.pimpleOptions.oscillationLimiterFraction = 0
    solver.pimpleOptions.correctUntilConvergence = True
    solver.pimpleOptions.massTransferSafetyFactor = 0.1
    solver.pimpleOptions.maxTInterfaceDdt = 10000
    solver.pimpleOptions.enthalpyStabilizationMode = "source"

    solver.pimpleOptions.add_residual_control_on_field(
        fieldName="p_rgh",
        tolerance=1e-5,
        relTol=0,
        useFirstPISOInitialResidual=True
    )
    solver.pimpleOptions.add_residual_control_on_field(
        fieldName="h.liquid",
        tolerance=1e-5,
        relTol=0
    )

    solver.add_relaxation_on_equation('".*"', 1)
    solver.add_relaxation_on_field('"alpha.*"', 0.5)
    solver.add_relaxation_on_field('"dmdt.*"', 0.125)
    solver.add_relaxation_on_field("T.interface", 0.125)
    solver.add_relaxation_on_field("T.interfaceFinal", 0.125)
    solver.add_relaxation_on_field("h.vapour", 0.0125)
    solver.add_relaxation_on_field("h.vapourFinal", 0.0125)