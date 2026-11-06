# run.py: write the case to case/, mesh both regions and run GeN-Foam (log in
# case/log.GeN-Foam; about 2 minutes on one core)
import foamForNuclear as ffn

from case import build_case

if __name__ == "__main__":
    case, fluid, wall = build_case()
    case.clean()
    case.export_to_openfoam()
    ffn.run_preprocessing(case)     # blockMesh of both regions
    ffn.run(case)                   # GeN-Foam (case/log.GeN-Foam)
