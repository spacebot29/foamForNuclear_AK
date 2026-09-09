# Zircaloy alpha/beta phase transition verification

This cladding-only case verifies OFFBEAT's Zircaloy alpha/beta phase-transition
model (beta-phase fraction versus temperature) against the Massih model's
reference curves (`modelEq`, `modelPlusMinus`). Two clad temperature histories
are used: a fast ±10 K/s ramp (`betaFraction`/`T`) and a quasi-equilibrium ramp
(`betaFractionEq`/`TEq`).

The test reads the equilibrium beta fraction at T = 1150 K and checks its
relative error against the Massih-model reference value (0.401681), using a
tolerance of 0.5%.

Tags: [![badge](https://img.shields.io/badge/OFFBEAT-mechanics-purple.svg)]()