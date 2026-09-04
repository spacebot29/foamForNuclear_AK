# Zircaloy alpha/beta phase transition verification

Cladding-only case verifying OFFBEAT's Zircaloy alpha/beta phase transition
model (beta phase fraction vs temperature) against the Massih model
reference curves (`modelEq`, `modelPlusMinus`). Two clad temperature
histories are run: a fast ±10 K/s ramp (`betaFraction`/`T`) and a
quasi-equilibrium ramp (`betaFractionEq`/`TEq`).

The test reads the equilibrium beta fraction at T = 1150 K and checks its
relative error against the Massih-model reference value (0.401681) against a
0.5% tolerance.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-mechanics-purple.svg)]()
