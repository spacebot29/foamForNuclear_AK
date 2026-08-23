# Applicability of two-phase flow closures

This document records the physical scope of the two-phase closures
implemented in foamForNuclear.

A published equation range, an experimental comparison range and a
foamForNuclear validation range are not interchangeable. They are
therefore listed separately whenever sufficient information is
available.

---

## Tomiyama slightly-contaminated drag

foamForNuclear runtime name:

    TomiyamaModerate

Implemented correlation:

    Cd = max[
        min(
            24/Re (1 + 0.15 Re^0.687),
            72/Re
        ),
        (8/3) Eo/(Eo + 4)
    ]

with

    Eo = g (rho_c-rho_d) d_b^2 / sigma

### Physical scope

- gas bubble dispersed in a continuous liquid;
- single-bubble drag correlation;
- slightly contaminated interface;
- deformation represented through the Eotvos-number branch.

No explicit bubble-swarm correction is included.

### Original comparison envelope

Tomiyama et al. (1998) compared the proposed correlations over
approximately

    1e-3 < Re < 1e5
    1e-2 < Eo < 1e3
    1e-14 < Mo < 1e7

These are comparison ranges, not hard numerical bounds.

### Implementation restrictions

Surface tension is currently supplied as a scalar model input.

---

## Ishii-Zuber drag

Primary reference:

    Ishii and Zuber (1979)

The implementation follows the dispersed-flow drag framework based on
mixture viscosity and regime-dependent drag behavior.

### Physical scope

The underlying Ishii-Zuber theory addresses dispersed bubbles, droplets
and particles. The present foamForNuclear implementation is restricted
to dispersed gas bubbles in a continuous liquid phase.

Concentration effects enter through the mixture-viscosity treatment.

No additional hard applicability limits are imposed beyond those of
the implemented correlation.

---

## Constant lift coefficient

foamForNuclear runtime name:

    constantLift

This model uses a user-specified constant dimensionless lift
coefficient:

    F_L = Cl alpha_d rho_c
          (U_d - U_c) x curl(U_c)

where the phase ordering is specified explicitly through
`dispersedPhase` and `continuousPhase`.

`Cl` is a model input rather than a correlation prediction. Positive
and negative values are permitted. No physical validity or experimental
validation envelope is implied by the constant-coefficient model.

---

## Tomiyama lift

Primary reference:

    Tomiyama et al. (2002)

Implemented low/moderate modified-Eotvos branches:

    Cl = min[0.288 tanh(0.121 Re), f(Eod)]     Eod < 4

    Cl = f(Eod)                                4 <= Eod <= 10.7

The current implementation stops with an error for

    Eod > 10.7

rather than silently extending the correlation.

### Physical scope

The original experiments concerned single air bubbles in simple shear
flows of glycerol-water solutions.

The reported experimental Eotvos-number interval was approximately

    1.39 <= Eo <= 5.74

This experimental interval must not be confused with the wider
piecewise equation domain.

---

## Shaver-Podowski lift correction

The model modifies a user-specified nominal lift coefficient `Cl0`
close to the wall.

With

    eta = y/d_b

the damping factor is

    0                                       eta < 0.5

    3(2 eta - 1)^2 - 2(2 eta - 1)^3         0.5 <= eta <= 1

    1                                       eta > 1

and

    Cl = Cl0 * damping

### Physical scope

- dispersed bubbly flow;
- near-wall correction to an underlying nominal lift coefficient;
- intended to suppress the non-physical near-wall lift behavior.

`Cl0` is not universal and is therefore an explicit input.

The wall-damping function itself contains no calibration coefficient.

---

## Burns turbulent dispersion

The implemented force is the Favre-averaged-drag turbulent-dispersion
form written using the dispersed-phase volume-fraction gradient.

### Physical assumptions

- continuous/dispersed two-phase description;
- turbulent dispersion originates from fluctuations of interfacial drag;
- eddy-diffusivity closure;
- turbulent transport based on continuous-phase turbulence;
- approximately linearized mean drag response.

The turbulent Schmidt number is an input.

`residualAlpha` is a numerical limiter, not a physical model parameter.

---

## Logarithmic turbulent dispersion

The logarithmic formulation uses

    D_TD = C0 nut_c / sigma_TD

and

    v_TD =
        D_TD [
            grad(log(alpha_d))
          - grad(log(alpha_c))
        ]

with the interfacial force constructed from the linearized drag
coefficient.

For a binary system with

    alpha_c = 1-alpha_d

and equal turbulent Schmidt numbers, `C0 = 1`, the logarithmic and
Burns formulations are analytically equivalent away from
volume-fraction regularization.

### Physical scope

Same Favre-averaged-drag family as Burns.

### Implementation scope

Current implementation:

- isotropic turbulent diffusivity;
- constant turbulent Schmidt/Prandtl number;
- scalar calibration multiplier.

Not implemented:

- tensorial turbulent diffusivity;
- volume-fraction smoothing;
- additional inertial corrections.

`residualAlpha` regularizes logarithms only and does not extend the
physical applicability of the closure.

---

## Lopez de Bertodano turbulent dispersion

Implemented constant-coefficient form:

    M_TD,d =
        -Ctd rho_c k_c grad(alpha_d)

### Physical scope

- dispersed bubbly gas;
- turbulent continuous liquid;
- turbulent kinetic energy supplied by the continuous phase.

`Ctd` is empirical and system-dependent.

No universal numerical range for `Ctd` is enforced by the
implementation.

The constant-Ctd closure does not explicitly account for bubble
response time or turbulent Stokes-number dependence.

---

## Lubchenko wall lubrication

Primary reference:

    Lubchenko et al. (2018)

The model regularizes turbulent dispersion close to a wall.

For

    y < d_b/2

the geometric factor is

    G =
        (d_b - 2y)
        /
        [ y (d_b-y) ]

and is zero outside this region.

### Physical scope

- near-wall bubbly flow;
- geometry based on finite-size bubbles approaching a wall;
- intended to remove the non-physical near-wall void-fraction
  singularity arising from unresolved bubble geometry.

The original formulation introduces no additional calibration
coefficient.

### Current foamForNuclear implementation

The present implementation is intentionally restricted to:

- logarithmic/FAD turbulent dispersion;
- Shaver-Podowski near-wall lift correction.

The Lubchenko methodology itself is more general than this software
restriction.

---

## RNG k-epsilon + Sato

foamForNuclear runtime name:

    RNGkEpsilonSato

The continuous-liquid turbulent viscosity is

    nut =
        nut_RNG
      + Cnu alpha_g d_b |Ug-Ul|

with default

    Cnu = 0.6

### Physical scope

- dispersed gas bubbles;
- continuous turbulent liquid;
- bubble-induced agitation represented through an additional algebraic
  eddy viscosity.

No explicit bubble-induced source terms are added to the k or epsilon
transport equations.

The Sato contribution is an algebraic isotropic eddy-viscosity model
and does not explicitly resolve bubble-induced turbulence anisotropy
or its spectrum.

The use of RNG k-epsilon as the base shear-induced turbulence model is
a foamForNuclear implementation choice and should be distinguished
from the original Sato formulation.

---

## Tchen-Simonin dispersed-phase turbulence

foamForNuclear runtime name:

    TchenSimonin

The model provides an algebraic dispersed-phase turbulence response
based on continuous-phase turbulence, finite particle/bubble response
time and crossing-trajectory effects.

The implemented response includes:

- drag-dependent response time;
- added-mass contribution;
- continuous-phase energetic-eddy time scale;
- crossing-trajectory correction;
- dispersed-phase turbulent kinetic energy;
- dispersed-phase eddy viscosity.

The eddy-viscosity expression is evaluated in its algebraically
reduced form to avoid subtractive floating-point cancellation.

### Physical scope

The underlying Tchen-Simonin framework applies to dispersed entities
interacting with continuous-phase turbulence. The present
foamForNuclear implementation is restricted to dispersed gas bubbles
in a continuous liquid phase.

The model assumes:

- local-equilibrium/algebraic turbulence response;
- turbulence primarily supplied by the continuous phase.

### Limitations

- not a transported dispersed-phase Reynolds-stress model;
- no explicit dispersed-phase turbulence transport equations;
- assumptions inherited from Tchen-type response theory and subsequent
  Eulerian extensions must be respected.

No foamForNuclear experimental validation envelope is claimed here
until a dedicated validation case is included in the repository.

---

## Numerical versus physical limits

The following quantities appearing in implementations are numerical
safeguards and must not be interpreted as correlation-validity limits:

- residual phase fractions;
- minimum bubble diameter;
- minimum CdRe;
- minimum turbulent kinetic energy;
- minimum dissipation;
- minimum response or interaction time.

Where a physical correlation is requested outside an explicitly
implemented mathematical range, an explicit error is preferred over a
silent extrapolation.
