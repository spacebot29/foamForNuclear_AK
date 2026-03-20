# Pump Models for `pressureJumpAMI`

## Overview

The pump model hierarchy provides a runtime-selectable way to compute the pressure jump
imposed by a pump across a `pressureJumpAMI` patch pair. The model is specified via a
`pump {}` sub-dictionary inside the relevant AMI patch entry in `p_rgh`.

### Class hierarchy

```
pumpModel                        (abstract base, src/fvPatchFields/.../pumpModels/)
├── polynomialPumpModel          (type "polynomial")
└── homologousPumpModel          (type "homologous")
        └── pumpInertiaModel     (optional sub-object, speed ODE)
```

All models return a **pressure rise** [Pa] from `pumpHead(volFlow, rhoMean, magG)`, which
is applied as the jump condition:

```
ΔP = pump->pumpHead(Q, ρ_mean, |g|)
```

where `Q = gSum(alphaPhi)` is the **volumetric** flow rate [m³/s] summed over the owner
AMI patch face list.

---

## 1. Polynomial model (`type polynomial`)

### Equations

The head [m] is a polynomial in volumetric flow rate Q [m³/s]:

```
h(Q) = c₀ + c₁ Q + c₂ Q² + …    [m]
```

Speed affinity laws are applied when a `speedTable` is provided. Defining the speed ratio
`r = N(t) / N_nominal`, the affinity-corrected coefficients become:

```
cᵢ_eff = cᵢ · r^(2-i)
```

so that `h ∝ r²` at fixed Q/N (strict affinity). The final pressure rise is:

```
ΔP = h(Q) · ρ_mean · |g|    [Pa]
```

### Dictionary syntax

```cpp
"pumpPatchAMI"
{
    type            pressureJumpAMI;
    patchType       conditionalCyclicAMI;
    bernoulli       off;
    pump
    {
        type        polynomial;
        coeffs      (c0 c1 c2 ...);   // h [m] = c0 + c1*Q + c2*Q^2 + ...

        // Optional: time-varying speed (affinity scaling)
        speedTable  table ((t0 N0)(t1 N1)...);
        nominalSpeed 1500;             // [rpm or rad/s, consistent with table]
    }
}
```

> **Backward compatibility.** The old flat keyword `pumpCoeffs (c0 c1 c2)` is still
> accepted but triggers a deprecation warning. Migrate to the `pump {}` sub-dict form.

---

## 2. Homologous model (`type homologous`)

### Background

The homologous (four-quadrant) pump model follows the TRACE thermal-hydraulics code
methodology. It represents the pump head as a **normalized** function of normalised flow
and speed, which allows a single set of curves to describe all four operating quadrants
(forward/reverse pump, forward/reverse flow).

### Normalisation

```
q*   = Q / QR          (dimensionless volumetric flow)
ω*   = ω / ωR          (dimensionless angular speed)
h*   = h / HR          (dimensionless head)
```

where `QR`, `HR`, `ωR` are the rated (design-point) values. The curves are then stored
as piecewise-linear tables of `h*` versus an abscissa `x ∈ [-1, 1]`.

### Four-quadrant dispatch

The model selects one of four segments depending on which of `|q*|` or `|ω*|` dominates:

| Condition | Segment | Abscissa `x` | Table value `y` | Recover `h*` |
|-----------|---------|--------------|-----------------|--------------|
| `\|ω*\| ≥ SMALL` and `\|q*/ω*\| ≤ 1`, `ω* > 0` | seg1 | `q*/ω*` | `h*/ω*²` | `y · ω*²` |
| `\|q*\| > SMALL` and `\|q*/ω*\| > 1`, `q* > 0` | seg2 | `ω*/q*` | `h*/q*²` | `y · q*²` |
| `\|q*\| > SMALL` and `\|q*/ω*\| > 1`, `q* < 0` | seg3 | `ω*/q*` | `h*/q*²` | `y · q*²` |
| `\|ω*\| ≥ SMALL` and `\|q*/ω*\| ≤ 1`, `ω* < 0` | seg4 | `q*/ω*` | `h*/ω*²` | `y · ω*²` |

The abscissa `x` is always in [-1, 1] by construction, so the table need only cover that
range. Values outside the table range are clamped to the nearest endpoint (FIXED
extrapolation).

### Final pressure rise

```
ΔP = h* · HR · ρ_mean · |g|    [Pa]
```

### Speed control

Exactly one of the following three modes is active:

| Priority | Keyword present | Behaviour |
|----------|-----------------|-----------|
| 1 | `speedTable` | `ω(t)` prescribed from a time-interpolation table |
| 2 | `inertia {}` | `ω` integrated from the torque-balance ODE (see §3) |
| 3 | neither | `ω = omega0` constant |

### Dictionary syntax

```cpp
pump
{
    type        homologous;

    QR          0.05;       // rated volumetric flow [m3/s]
    HR          0.1125;     // rated head [m]
    omegaR      1.0;        // rated angular speed [rad/s]
    omega0      1.0;        // initial / constant speed [rad/s]

    // Optional: prescribed speed override
    // speedTable  table ((0 1.0)(50 0.0));

    // Four-quadrant head tables: list of (x  y) pairs, x in [-1,1]
    seg1Head    ( (-1.0 1.0) (-0.75 1.1458) ... (1.0 1.0) );
    seg2Head    ( (-1.0 1.0) (-0.75 0.4167) ... (1.0 1.0) );
    seg3Head    ( (-1.0 -1.0) ...           ... (1.0 -1.0) );
    seg4Head    ( (-1.0 -1.0) ...           ... (1.0 -1.0) );

    // Optional: inertia ODE for pump coastdown (see §3)
    // inertia { ... }
}
```

### Deriving curves from a known polynomial

If the pump head at rated speed is described by `h(Q) = a + b·Q²` [m], rated parameters
can be chosen as:

```
QR  = any convenient flow scale
HR  = a + b·QR²           (head at the chosen rated point)
ωR  = desired speed scale
```

The normalised head in each quadrant then follows analytically. For `h = 0.15 - 15 Q²`
with `QR = 0.05`, `HR = 0.1125`:

| Segment | y(x) |
|---------|------|
| seg1 | `4/3 − x²/3` |
| seg2 | `4x²/3 − 1/3` |
| seg3 | `1/3 − 4x²/3` |
| seg4 | `x²/3 − 4/3` |

Because these are quadratic, a 9-point table (Δx = 0.25) resolves the curves to within
~1% linear-interpolation error at the typical operating point. Finer tables reduce the
residual discrepancy further.

---

## 3. Pump inertia model (`inertia {}`)

Enables pump coastdown simulation. When active, `ω` is no longer prescribed but
integrated from a torque-balance ODE. The motor is assumed tripped (zero driving torque).

### Torque balance ODE

```
I · dω/dt = − T_hy(q*, ω*) − T_f(ω)
```

**Hydraulic torque** uses the same four-quadrant dispatch as the head model:

```
β  = table_lookup(torque segment, x)   (dimensionless, same x as head)
T_hy = β · TR · (ρ_mean / ρR)          [N·m]
```

**Friction torque** (polynomial in ω):

```
T_f = sign(ω) · C0
    + C1 · (ω/ωR)
    + C2 · (ω|ω| / ωR²)
    + C3 · (ω³ / ωR³)
```

**Explicit Euler integration** (once per time step, guarded against PISO sub-iterations):

```
ω^{n+1} = ω^n − (Δt / I) · (T_hy + T_f)
```

### Numerical stability

The ODE is explicit, so the time step must be small relative to the mechanical time
constant `τ = I / T_total`. For typical pump parameters a stable Δt satisfies:

```
Δt  ≪  I / (β_max · TR + C1)
```

GeN-Foam's adaptive time stepping (`adjustTimeStep on`) handles this automatically.

### Dictionary syntax

```cpp
inertia
{
    inertia         1000.0;         // moment of inertia I [kg·m2]
    TR              55.1;           // rated torque [N·m]
    rhoR            998.0;          // rated coolant density [kg/m3]

    // Four-quadrant torque tables (same format as head tables)
    seg1Torque  ( (-1.0 -1.0) (0.0 0.0) (1.0 1.0) );
    seg2Torque  ( (-1.0 -1.0) (0.0 0.0) (1.0 1.0) );
    seg3Torque  ( (-1.0 -1.0) (0.0 0.0) (1.0 1.0) );
    seg4Torque  ( (-1.0 -1.0) (0.0 0.0) (1.0 1.0) );

    // Friction polynomial coefficients [C0  C1  C2  C3]
    // T_f = sign(ω)·C0 + C1·(ω/ωR) + C2·(ω|ω|/ωR²) + C3·(ω³/ωR³)
    frictionCoeffs  (0.0  5.0  0.0  0.0);

    // Optional: pump runs at omega0 until this time, then ODE takes over
    // Default: 0 (coastdown starts from t=0)
    tripTime        1500;       // [s]
}
```

---

## 4. Source file layout

```
src/fvPatchFields/thermalHydraulics/pressureJumpAMI/
├── pressureJumpAMIFvPatchScalarField.H / .C   ← applies ΔP, logs Q/head/omega
└── pumpModels/
    ├── pumpModel.H / .C                        ← abstract base + RTTI selector
    ├── newPumpModel.C                          ← runtime selection table
    ├── polynomialPumpModel/
    │   ├── polynomialPumpModel.H / .C
    └── homologousPumpModel/
        ├── homologousPumpModel.H / .C
        └── pumpInertiaModel.H / .C
```

The library is compiled as `libFvPatchFields.so` via `wmake` in
`src/fvPatchFields/`.

---

## 5. Runtime output

At every call to `updateCoeffs` the solver prints:

```
Pump [<patchName>]  Q = <value> m3/s  head = <value> Pa  omega = <value> rad/s
```

This can be used to monitor convergence, compare operating points across runs, and
verify that the pump speed is evolving as expected during a transient.

---

## 6. Tutorial cases

Three variants of the `closedLoop` single-phase piping network are provided to
demonstrate and cross-verify the models:

| Directory | Pump model | Speed | Purpose |
|-----------|------------|-------|---------|
| `closedLoopPolynomial` | `polynomial` | constant | New dict syntax; must match original `pumpCoeffs` results |
| `closedLoopHomologous` | `homologous` | constant `omega0 = 1` | Four-quadrant curves derived analytically from the polynomial; operating point should match within table interpolation error (~0.5%) |
| `closedLoopHomologousInertia` | `homologous` + `inertia {}` | ODE (coastdown) | Seeded from converged `closedLoopHomologous` state; pump decelerates from ω=1 rad/s with τ ≈ I/T ≈ 9 s |

### Verified operating points (at convergence, ω = 1 rad/s)

| Model | Q [m³/s] | ΔP [Pa] |
|-------|----------|---------|
| Polynomial | 0.09756 | 70.75 |
| Homologous (9-pt table) | 0.09802 | 71.37 |

The 0.46% Q difference is due to linear interpolation error of the quadratic curve near
the seg2 zero-crossing (x ≈ 0.51). It is reduced by using denser tables and cannot be
eliminated entirely with piecewise-linear interpolation.
