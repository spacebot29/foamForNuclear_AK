# run.py: write the case to case/, mesh the three regions and run GeN-Foam
# (log in case/log.GeN-Foam; about 2.5 minutes on one core)
import foamForNuclear as ffn

from case import build_case

if __name__ == "__main__":
    case, fluid, wallTM, wallE = build_case()
    case.clean()
    case.export_to_openfoam()
    ffn.run_preprocessing(case)     # blockMesh of the three regions
    ffn.run(case)                   # GeN-Foam (case/log.GeN-Foam)
