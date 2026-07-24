# Two-phase interfacial momentum framework

## Objective

Complete the existing foamForNuclear `twoPhase` thermal-hydraulics
module with modular fluid-fluid interfacial momentum closures.

The framework must remain general and must not contain MSRE-specific
physics.

## Existing formulation

The current two-phase solver uses:

- `fluid1`
- `fluid2`
- `FFPair`
- fluid-fluid drag
- scalar dispersion model
- virtual mass
- interfacial area
- phase change
- fluid-fluid heat transfer

## Required extension

The fluid-fluid interfacial momentum exchange is written as

M12 = Mdrag + Mlift + MturbulentDispersion
      + MwallLubrication + MvirtualMass

Each contribution must:

1. be runtime selectable;
2. act with equal and opposite signs on the two phases;
3. be independently writable as a vector field;
4. default to `none` where absent;
5. preserve existing dictionaries and cases.

## Initial models

### Verification models

- `none`
- `constantLift`
- `constantTurbulentDispersion`
- `noneWallLubrication`

### BAMF port

- Tomiyama drag
- Shaver-Podowski lift
- Burns turbulent dispersion
- standard k-epsilon turbulence

### Near-wall extension

- Lubchenko wall treatment

## Diagnostics

The solver must optionally write:

- `Mdrag.<pair>`
- `Mlift.<pair>`
- `MturbulentDispersion.<pair>`
- `MwallLubrication.<pair>`
- `MinterfacialTotal.<pair>`

The volume-integrated action-reaction error must also be reported.

## Application sequence

1. Code-level force and action-reaction verification.
2. One Liu-Bankoff BAMF porting case.
3. H1 MSRE-equivalent loop.
4. Pump-bowl Chen refinement.
5. Xenon transport and stripping.
6. Full-resolution MSRE.
