# 3D Small-SFR: Steady-State

In this case, a steady-state fully coupled neutronics and thermalhydraulics simulation of a small SFR core is performed. The initial condition corresponds to the hot-zero-power configuration. Feedback from fuel temperature, cladding temperature, coolant density are included. 

---

# Tasks

1. **Complete the regionsDict dictionary.** In regionDict, change the regionSolvers and mappings entries to correctly set-up the physics of the problem. In order to select the correct coupling fields, please refer to the field names table in https://foamfornuclear.gitlab.io/foamForNuclear/stable/standard/usersguide/GeN-Foam/coupling.html
2. **Complete the controlDict.** In system/controlDict, follow the comments to fill the dictionary to set up the main simulation parameters
3. **Run case.** Run the simulation with GeN-Foam | tee log.GeN-Foam. To run in parallel do:
   - `decomposePar -allRegions`
   - `mpirun -np 4 GeN-Foam -parallel | tee log.GeN-Foam`
4. **Plot Results** Run the "plotResults.py" file to study the convergence of k-eff and fuel and coolant temperatures. Run the "compareKeff.py" script to check change in k-eff compared to the neutronics stand-alone case.