/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::timeDependentLumpedFluidSinkFvPatchScalarField

Description
    Rod-surface heat-sink boundary condition that ONLINE (in-solver)
    predicts the temperature Tg(t) of the FLUID surrounding the rod (a gas
    mixture or liquid water, chosen with the keyword "fluid") and, optionally,
    an insulated ceramic crucible temperature Tc(t), by integrating a coupled
    0-D energy balance each time step, and applies them as the convective /
    radiative sinks:

    \f[
        q = h_r (T_w - T_g) + \varepsilon\sigma (T_w^4 - T_{rad}^4)
    \f]

    with T_rad = Tc (crucible on) or a fixed wall temperature (crucible off).

    Coupled lumped model advanced each step (backward-Euler; radiation Tc^4
    frozen at the previous value -> a 2x2 linear solve):

        FLUID    : C_f(Tg)   dTg/dt  = h_r A_r (T_rod - Tg) - h_c A_c (Tg - Tc)
        CRUCIBLE : m_w c_w   dTc/dt  = eps sig A_r (T_rod^4 - Tc^4)
                                     + h_c A_c (Tg - Tc)          [no cooling]

    C_f is the heat capacity of the fluid node [J/K]:
      - fluid gas    : C_f = m_g c_v,mix(T)  (ideal Ar/H2O mixture)
      - fluid liquid : C_f = m_l c_p(T, p)   (pure water, IAPWS-IF97), with
                       m_l = rho(T0, p(t_start)) V constant (sealed capsule)
                       and p imposed by the user, constant or as a time
                       table (the capsule is not full: the water expands
                       freely at the imposed pressure).
    T_rod and A_r are taken from the cladding surface itself (area-weighted).
    Everything else (fluid nature/volume, fill state, crucible
    material+geometry, the coefficients) is read from this dictionary, so the
    model is fully self-contained and case-agnostic.

    gasScope:
      - "shared" : one fluid node (and crucible) driven by all patches
                   carrying this BC (area-weighted, MPI-reduced).
      - "local"  : each patch integrates its OWN gas+crucible body from its own
                   faces only (several gas temperatures).
      gasScope applies to the fluid node whatever the fluid.

    sinkPatches (optional): a patch-name list used ONLY in "shared" mode. When
    given, the shared rod area/temperature are aggregated over patches whose
    NAME matches this list, instead of over patches whose BC type is
    timeDependentLumpedFluidSink. Required when the BC is nested inside a
    wrapper (e.g. timeSequence), which masks the type from the type-based
    scan. If absent, the type-based aggregation is used.

    crucible (on/off): off -> the gas exchanges convectively with the rod and
    with a fixed wall (wallTemperature), and radiation goes to that wall.

    Liquid-mode diagnostics (warnings, printed once per run; the
    calculation always continues):
      - emissivity > 0 : liquid water is opaque to thermal infrared radiation
        (absorption length of order 1 to 100 micrometres between 3 and 20 um
        wavelength, G. M. Hale, M. R. Querry, Appl. Opt. 12 (1973) 555), so a
        rod-to-crucible radiative path through the water is unphysical.
      - fluid temperature >= Tsat(p) : bulk saturation reached (IF97 Eq. 31).
      - maximum wall temperature > Tsat(p) : boiling may start at the wall.
      - fluid temperature outside 273.15 to 623.15 K (IF97 Region 1).

    TIME-DEPENDENT HEAT-TRANSFER COEFFICIENTS
    Each of the two convective coefficients can be given EITHER as a constant
    OR as a time table, independently of the other and whatever the fluid:
      - h_r, rod <-> fluid   : hConvRodFluid   <value>  or  hConvRodFluidSeries  { }
      - h_c, fluid <-> wall  : hConvFluidWall  <value>  or  hConvFluidWallSeries { }
        ("wall" is the crucible when crucible on, the fixed wall at
        wallTemperature when crucible off.)
    The tables use OpenFOAM's Function1Types::Table, with the same syntax and
    the same code as the ...Series entries (e.g. alphaSeries) of OFFBEAT's
    timeDependentRadiativeConvectiveSink. They are evaluated once per time
    step at the current (user) time t, the end of the step, and the same
    value h(t) is used in the two places where the coefficient enters:
      1. the implicit Euler step of the lumped nodes (h_r A_r, h_c A_c);
      2. the Robin condition on the cladding faces (H_ = h_r(t)).
    This is consistent with the backward (implicit) Euler scheme, in which
    every coefficient of the step from t_old to t is taken at t [J. H.
    Ferziger, M. Peric, R. L. Street, "Computational Methods for Fluid
    Dynamics", 4th ed., Springer, 2020, Ch. 6].
    When a table is given, its constant counterpart is ignored (same rule as
    timeDependentRadiativeConvectiveSink). The keywords hConvRodGas and
    hConvGasCrucible are accepted as alternative names for a constant
    coefficient.

    TIME-DEPENDENT EMISSIVITY
    The emissivity can be given EITHER as a constant OR as a time table:
        emissivity  <value>   or   emissivitySeries { values (...); ... }
    Same Table class, same syntax and same rules as the h tables above
    (table used if present, evaluated once per step at the current time,
    clamp outside the table). The value eps(t) enters the two places where
    the emissivity is used:
      1. the radiation term of the crucible node in the lumped step,
         Q_r = eps sig A_r (<T_rod^4> - T_c^4);
      2. the linearised radiative coefficient of the Robin condition on the
         cladding faces, h_rad = eps sig (T_b^2 + T_r^2)(T_b + T_r).
    Every value (constant or table point) must lie in [0, 1]. The emissivity
    is the single effective value of the rod-crucible exchange used by this
    BC; for two long concentric cylinders the effective emissivity is
    1/[1/eps_rod + (r_rod/r_crucible)(1/eps_crucible - 1)] [F. P. Incropera
    et al., "Fundamentals of Heat and Mass Transfer", 6th ed., Wiley, 2007,
    Eq. (13.25)]. Intended use: an emissivity that rises as the cladding
    oxidises, without modelling the oxide layer.

    h COMPUTED BY THE BC: CHURCHILL-CHU, LIQUID WATER
    In liquid mode each coefficient can be computed instead of imposed:
        hConvRodFluidModel   input | churchillChu;   (default input)
        hConvFluidWallModel  input | churchillChu;   (default input)
        churchillChu
        {
            form        laminar;     // laminar (Ra <= 1e9) | allRa
            lengthRod   <m>;         // m, L of the rod correlation, required
                                     //  if hConvRodFluidModel churchillChu
            lengthWall  <m>;         // m, L of the crucible (or wall)
                                     //  correlation, required if
                                     //  hConvFluidWallModel churchillChu
            properties  film;        // film: at (T_w + T_f)/2 (default,
                                     //  convention of the correlation)
                                     //  | bulk: at T_f (comparison with
                                     //  system codes)
        }
    "input" keeps the behaviour described above (hConvRodFluid[Series],
    hConvFluidWall[Series]); with "churchillChu" these inputs are ignored for
    that coefficient. The correlation (see churchillChu.H for the definitions,
    the theory, the correlation and the sources) gives
        h = Nu k / L,  Nu = f(Ra, Pr),  Ra = g beta |T_w - T_f| L^3/(nu alpha),
    with the water properties of IAPWS-IF97 at the film temperature
    (T_w + T_f)/2 (or at T_f with properties bulk) and the liquid pressure
    p(t).
      - Rod: ONE h PER CLADDING FACE i, h_r,i = h(T_b,i, T_f), from the face
        temperature T_b,i and the (uniform) water temperature T_f. The water
        node receives exactly the heat leaving the faces:
            Q_rod = sum_i h_r,i A_i (T_b,i - T_f)
        (sum over all the faces of the sink group, wedge factor applied).
      - Crucible (or fixed wall): one h_c = h(T_c, T_f), the crucible being a
        single lumped node.
    Time discretisation: the coefficients are evaluated ONCE per time step, at
    the start of the step, from the state at the end of the previous step
    (face temperatures, T_f, T_c, p), and kept for all the outer iterations
    of the step. The same h_r,i are thus used in the lumped step and on the
    faces, with the same time coupling as an imposed h (the lumped step uses
    the face temperatures at the start of the step, the faces see the new
    water temperature). h depends weakly on the temperatures (h ~ dT^(1/4) in
    laminar flow), so no relaxation is applied.
    Diagnostics (information, the run continues): Ra > 1e9 with the laminar
    form, film temperature limited (near saturation), beta < 0 (below about
    4 degC); Ra and h ranges in the log line (writeLog on).

    h_r AS AN OUTPUT FIELD
        writeHField  on;     // default: on if hConvRodFluidModel churchillChu,
                             //          off otherwise
    With writeHField on, the BC creates (once, at construction) the
    volScalarField hRodFluid [W/m2/K]: zero in the cells and on every other
    patch, and on each patch of the sink the h_r used in the Robin condition
    at the current step (H_: the per-face Churchill-Chu value, or the imposed
    h_r(t), uniform). It is written at the write times like T and can be
    sampled at every step with patchProbes (patch claddingOuterSurface) or
    surfaceFieldValue. Once the field exists, EVERY timeDependentLumpedFluidSink
    of the case updates its own patch values (also a child with writeHField
    off, e.g. the gas stage after the water stage of a timeSequence
    wrapper), so the field always shows the h_r of the active stage. A patch
    whose BC is not timeDependentLumpedFluidSink keeps its last value (0 if
    never set). The radiative part (h_rad) is not included. Output only: the
    solution is the same with writeHField on or off.

    NUCLEATE BOILING ON THE CLADDING
        boilingModel  Rohsenow;   // none (default) | Rohsenow
        Csf           0.013;      // Rohsenow surface-fluid constant (default 0.013)
    Requires fluid liquid and hConvRodFluidModel churchillChu. On each
    cladding face i, at the start of every step (face temperature T_i, water
    temperature T_f, pressure p):
        q_SP,i = h_CC,i (T_i - T_f)            free convection (Churchill-Chu)
        q_NB,i = Rohsenow(T_i - T_sat(p))      nucleate boiling, 0 if T_i <= T_sat
                 [Incropera et al. 2007, Eq. 10.5; rohsenow.H]
    The face is in nucleate boiling if q_NB,i > q_SP,i (the larger flux is
    taken: the switch is automatic and the flux continuous at the switch).
      - free-convection face: as before, q = h_CC,i (T_b - T_f) (Robin
        condition, implicit in T_b and in the new water temperature);
      - boiling face: q_NB is linearised around T_i (source-term
        linearisation, S. V. Patankar, "Numerical Heat Transfer and Fluid
        Flow", Hemisphere, 1980, Sec. 4.2-6 and 7.2-3):
            q = q_NB,i + h_t,i (T_b - T_i),   h_t,i = dq_NB/dT = 3 q_NB,i/(T_i - T_sat)
        i.e. a Robin condition with H = h_t,i and sink temperature
        T_ref,i = T_i - q_NB,i/h_t,i, implicit in T_b. The cubic law makes
        a lagged q/(T - T_f) unstable at practical time steps; the
        linearised form is a Newton step on the face balance and is stable.
      - water node: receives h_CC,i A_i (T_i - T_f,new) from free-convection
        faces (as before) and q_NB,i A_i from boiling faces (subcooled
        boiling: the vapour condenses in the subcooled water, all the heat
        goes to the water node).
    Warnings (run continues): q_NB above the saturated critical heat flux
    (Zuber-Lienhard, conservative for subcooled water), water within 10 K of
    T_sat (bulk boiling not modelled). Outputs: number of boiling faces and
    maximum q_NB in the log, replay line lumpedStepNB; per-face q_NB, regime,
    H and T_ref in the time directories; with writeHField on, the field
    hRodFluid holds the effective h = q/(T_i - T_f) and a field
    rodFluidRegime (0 free convection, 1 nucleate boiling) is written.

    GAMMA HEATING OF THE WATER
        gammaHeating
        {
            pcfFluid            <value>; // W per MW of reactor power per cm3 of water
            reactorPowerSeries           // reactor power P(t) [MW], Function1 table
            {
                values ( (t P) ... );
            }
        }
    Liquid mode only (refused in gas mode). The water is heated directly by
    the gamma rays of the reactor (no transport by the rod surface). The
    power deposited in the water node over a step [t - dt, t] is
        Q_gamma = PCF * <P>_dt * V * 1e6     [W]
        <P>_dt  = (1/dt) * integral of P(t') dt' over the step   [MW]
    with PCF the power coupling factor of the water [W/(MW cm3)], V the
    water volume of the node (fluidVolume) [m3] (1e6 cm3 per m3). The time
    integral is exact for the piecewise-linear table (Function1 integrate),
    so the energy deposited over the run is integral(PCF P V) whatever the
    time step. The source is added to the energy balance of the water node
    (explicit, it does not depend on temperature):
        C_f (T_f,new - T_f)/dt = HRAT - HRA T_f,new - HCA (T_f,new - T_c,new) + Q_gamma
    The PCF and the reactor power come from the experiment description.
    The volume used is the initial one (V = fluidVolume): the mass of water
    is constant and the PCF is given per cm3 of water at the test
    conditions; the thermal expansion of the water is neglected. Outputs: P
    and Q in the log line, replay line lumpedStepG (t <P> Q PCF V).

    EMISSIVITY FROM THE OXIDE LAYER THICKNESS
        emissivityOxide
        {
            field               oxideThickness;   // optional (default): surfaceScalarField
                                                  //   of OFFBEAT's corrosion (solverDict 'corrosion')
            values              ( (S1 eps1) (S2 eps2) ... );  // (thickness [m]  eps [-])
            outOfBounds         clamp;
            interpolationScheme linear;
        }
    Replaces the emissivity of the cladding faces by eps_i = eps(S_i), S_i
    the oxide layer thickness of face i read at each evaluation from the
    boundary values of the field 'oxideThickness' (created by OFFBEAT's
    corrosion class, solverDict keyword corrosion constant | byPatch; faces
    of patches without a corrosion model keep S = 0, i.e. eps(0)). Not
    allowed together with emissivitySeries; the constant 'emissivity' is
    then not used. Used in
      - the Robin condition of each face: h_rad,i = eps_i sig (T_i^2 + T_c^2)(T_i + T_c);
      - the radiation to the crucible node of the lumped step:
            Q_r = sig sum_i eps_i A_i (T_i^4 - T_c^4)   (sink group, full circle)
        instead of eps sig A_r (<T^4> - T_c^4), so that the node receives
        exactly the sum of the face fluxes at the start of the step.
    Outputs: log "eps(oxide): mean, min, max; S mean, max"; replay line
    lumpedStepOX (t sum eps_i A_i, sum eps_i A_i T_i^4, mean eps, mean S, max S);
    the emissivity column of lumpedFluidSinkState is the area-weighted mean;
    fields emissivityOX and oxideThicknessOX (S used) written per face.

    CHURCHILL-CHU IN GAS MODE AND CURVATURE FACTOR
        fluid               gas;
        xH2O                <value>;
        hConvRodFluidModel  churchillChu;      // accepted in gas mode
        hConvFluidWallModel churchillChu;
        churchillChu
        {
            form        laminar;               // laminar (Ra <= 1e9) | allRa
            properties  film;                  // film | bulk
            lengthRod   <m>;                   // m
            lengthWall  <m>;                   // m
            curvature   cebeci;                // optional: none (default) | cebeci
            diameter    <m>;                   // m, outer cladding diameter (with cebeci)
        }
    Gas mode: the Churchill-Chu coefficient (same correlation, same forms
    and options as in the liquid) with the properties of the Ar-H2O mixture
    (gasMixture.H: dilute-gas argon of Lemmon & Jacobsen 2004, dilute-gas
    steam of IAPWS 2008/2011, Wilke and Mason-Saxena mixing, NIST-JANAF c_p,
    ideal-gas density and beta = 1/T) at the pressure of the sealed capsule
        p = m_gas R_s T_f / V      (= fillPressure at T_f = initialTemperature)
    taken, like T_f, at the start of the step. curvature cebeci multiplies the
    h of every CLADDING face (not the crucible wall) by
        1 + 0.3 xi^0.909,  xi = 32^(1/2) Gr_L^(-1/4) L / D,  Gr_L = Ra / Pr
    [T. Cebeci, Proc. 5th IHTC, 1974; C. O. Popiel, Heat Transfer Eng. 29
    (2008) 521-536], gas or liquid, L the Churchill-Chu length of the face;
    warning if xi > 5. ringCorrection is accepted in gas mode. The lumpedStepCC
    line gives the gas pressure of the correlation in its p column (Tsat 0).
    Boiling and gamma heating stay liquid-only.

    THERMOCOUPLE RINGS, OWN CHURCHILL-CHU LENGTHS
        ringCorrection
        {
            hFactor        1;          // optional (default 1): factor on h_CC of every ring face
            shoulderLength width;      // optional (default width): L of the two shoulders,
                                       //   width  : rOuter - rInner   (option 1)
                                       //   height : zMax - zMin       (option 3)
            tolerance      1e-6;       // optional (default 1e-6 m): geometric tolerance
            rings
            (
                TC1 { rInner <m>; rOuter <m>; zMin <m>; zMax <m>; }
                ...
            );
        }
    Liquid or gas mode, with hConvRodFluidModel churchillChu only (per-face
    path). In the 2D axisymmetric mesh a cladding thermocouple is a full
    annular collar (r = rInner to rOuter, z = zMin to zMax); the real sheathed
    thermocouple covers only part of the perimeter, hence hFactor.
    Hypothesis: the collar protrudes through the boundary layer of the
    cladding (delta ~ 5 x Ra_x^(-1/4)) and starts its own boundary layer,
    so the Churchill-Chu length of its faces is its own size instead of
    churchillChu/lengthRod. A face with centre c (r = sqrt(x^2 + y^2), z)
    belongs to ring k if (tol = tolerance)
        outer face     : |r - rOuter| <= tol and zMin - tol <= z <= zMax + tol
                         L = zMax - zMin
        lower shoulder : |z - zMin| <= tol and rInner - tol <= r <= rOuter + tol
        upper shoulder : |z - zMax| <= tol and rInner - tol <= r <= rOuter + tol
                         L = rOuter - rInner (width) or zMax - zMin (height)
    and then h_i = hFactor * h_CC(T_i, T_f, L_i) wherever h_CC is used
    (Robin condition, HRA/HRAT, boiling switch, hRodFluid). Every other face
    keeps L = lengthRod. The correlation is unchanged (vertical plate,
    Churchill & Chu 1975, same form and properties as the other faces).
    The classification is done once, on the face centres of the first
    evaluation (start of the run), and kept (ringIdxCache_): a later
    deformation of the mesh does not change it.
    A ring with no outer face, no lower or no upper shoulder in the sink
    group stops the run (FatalError: wrong radius or height). Outputs: log
    "ring: faces N, hFactor F, shoulders width|height", the geometry of every
    ring printed once, written fields ringFaceRC (ring index + 1, 0 elsewhere),
    ringKindRL (1 outer, 2 lower shoulder, 3 upper shoulder) and ringLengthRL
    (Churchill-Chu length used on every face, m).

    \par Documentation
        See timeDependentLumpedFluidSinkFvPatchScalarField.yaml for full options reference.

Usage (0/T), all keywords optional (defaults shown)
    \verbatim
    "claddingOuterSurface|cladBottom_.*|cladTop_.*"
    {
        type            timeDependentLumpedFluidSink;

        // nature of the fluid around the rod
        fluid              gas;       // gas | liquid

        // ---- heat-transfer coefficients [W/m2/K] --------------
        // h_r, rod <-> fluid: EITHER a constant
        hConvRodFluid      13;        //  (alternative name hConvRodGas)
        // OR a time table, (time [s]  h [W/m2/K]); if present, it is used
        // and hConvRodFluid is ignored:
        // hConvRodFluidSeries
        // {
        //     values ( (t1 h1) (t2 h2) ... );
        //     outOfBounds         clamp;     // end values kept outside the table
        //     interpolationScheme linear;
        // }
        // h_c, fluid <-> crucible (or fixed wall): EITHER a constant
        hConvFluidWall     13;        //  (alternative name hConvGasCrucible)
        // OR a time table, same syntax:
        // hConvFluidWallSeries
        // {
        //     values ( (t1 h1) (t2 h2) ... );
        //     outOfBounds         clamp;
        //     interpolationScheme linear;
        // }
        // emissivity [-], in [0, 1]: EITHER a constant
        emissivity         0.8;
        // OR a time table, (time [s]  eps [-]); if present, it is used
        // and emissivity is ignored:
        // emissivitySeries
        // {
        //     values ( (t1 eps1) (t2 eps2) ... );
        //     outOfBounds         clamp;
        //     interpolationScheme linear;
        // }

        // model options
        gasScope           shared;    // shared | local
        // sinkPatches ("cladding.*" "cladBottom_.*" "cladTop_.*"); // optional, shared-by-name
        crucible           on;        // on | off
        wedgeFactor        14400;     // full circle / mesh wedge slice

        // fluid nature & fill state
        xH2O               0.0;       // gas only: H2O mole fraction (0=argon .. 1=steam)
        fluidVolume        5.969e-3;  // m3, real volume of gas or liquid
                                      //  (alternative name gasVolume);
                                      //  for a liquid: volume at the start
        fillPressure       7.7555389e5;// Pa, gas only: sets the gas mass
                                      //  with initialTemperature
        initialTemperature 301.15;    // K (fluid & crucible start temp)

        // liquid only, REQUIRED for fluid liquid: imposed pressure,
        //       EITHER a constant
        liquidPressure     7.0e5;     // Pa
        //       OR a time table, (time [s]  p [Pa]):
        // liquidPressureSeries
        // {
        //     values ( (t1 p1) (t2 p2) ... );
        //     outOfBounds         clamp;
        //     interpolationScheme linear;
        // }

        // crucible material + geometry (tube)
        crucibleDensity        5720;  // kg/m3
        crucibleCp             400;   // J/kg/K
        crucibleInnerRadius    2.69e-2;// m (also sets the fluid-exchange area)
        crucibleOuterRadius    3.769e-2;// m
        crucibleHeight         33.1e-2;// m

        wallTemperature    308;       // K, radiative sink used only if crucible off

        writeLog           off;       // on: one log line per time step with
                                      //  t, Tfluid, Tcrucible, h_r, h_c and,
                                      //  for a liquid, p, Tsat, m
        kappa              k;
        value              $internalField;
    }
    \endverbatim

Examples
    The keywords not shown take the defaults of the Usage block above.

    1. Gas, constant coefficients:
    \verbatim
        type               timeDependentLumpedFluidSink;
        fluid              gas;
        hConvRodFluid      <value>;
        hConvFluidWall     <value>;
        xH2O               <value>;
        fluidVolume        <value>;
        fillPressure       <value>;
        initialTemperature <value>;
    \endverbatim

    2. Gas, h_r given as a time table (linear between the points;
       outOfBounds clamp keeps the end values outside the table), h_c
       constant:
    \verbatim
        type               timeDependentLumpedFluidSink;
        fluid              gas;
        hConvRodFluidSeries
        {
            values ( (t1 h1) (t2 h2) ... );
            outOfBounds         clamp;
            interpolationScheme linear;
        }
        hConvFluidWall     <value>;
        xH2O               <value>;
        fluidVolume        <value>;
        fillPressure       <value>;
        initialTemperature <value>;
    \endverbatim

    3. Liquid water, constant coefficients:
    \verbatim
        type               timeDependentLumpedFluidSink;
        fluid              liquid;
        hConvRodFluid      <value>;
        hConvFluidWall     <value>;
        emissivity         0;
        fluidVolume        <value>;
        liquidPressure     <value>;
        initialTemperature <value>;
    \endverbatim

    4. Liquid water, h_r changing over one time step at time t1 (two table
       points one time step apart), h_c constant:
    \verbatim
        type               timeDependentLumpedFluidSink;
        fluid              liquid;
        hConvRodFluidSeries
        {
            values ( (t1 h1) (t1+dt h2) );
            outOfBounds         clamp;
            interpolationScheme linear;
        }
        hConvFluidWall     <value>;
        emissivity         0;
        fluidVolume        <value>;
        liquidPressure     <value>;
        initialTemperature <value>;
    \endverbatim

    5. Gas, emissivity rising with time (cladding oxidation), constant
       coefficients:
    \verbatim
        type               timeDependentLumpedFluidSink;
        fluid              gas;
        hConvRodFluid      <value>;
        hConvFluidWall     <value>;
        emissivitySeries
        {
            values ( (t1 eps1) (t2 eps2) ... );
            outOfBounds         clamp;
            interpolationScheme linear;
        }
        xH2O               <value>;
        fluidVolume        <value>;
        fillPressure       <value>;
        initialTemperature <value>;
    \endverbatim

    Note on lists of constant values: between two table points the linear
    interpolation (1-s) h + s h can differ from h by one unit in the last
    place (about 1e-16 relative).

    Inside a timeSequence wrapper, give sinkPatches in "shared" mode (see
    above), e.g. sinkPatches ("claddingOuterSurface" "cladBottom_.*" "cladTop_.*");

SourceFiles
    timeDependentLumpedFluidSinkFvPatchScalarField.C
    waterLiquid.H
    churchillChu.H
    rohsenow.H
    gasMixture.H
    gasChurchillChu.H

\mainauthor
    H. Fuentes - PSI (Paul Scherrer Institut, Switzerland)

\date
    October 2026

\*---------------------------------------------------------------------------*/

#ifndef timeDependentLumpedFluidSinkFvPatchScalarField_H
#define timeDependentLumpedFluidSinkFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"
#include "Switch.H"
#include "wordRe.H"
// Time tables (liquid pressure, coefficients, emissivity): OpenFOAM's
// Function1 Table, as the ...Series entries of
// timeDependentRadiativeConvectiveSink.
#include "Table.H"

// Forward declaration; rohsenow.H (with IF97.H) is included in the
// .C only, so that the headers of other files do not pull in IF97.H
namespace rohsenow { struct SatProperties; }
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class timeDependentLumpedFluidSinkFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class timeDependentLumpedFluidSinkFvPatchScalarField
:
    public fvPatchField<scalar>
{
    // Private data
        //- Name of the thermal conductivity field
        word kappaName_;

        //- Convective coefficients and emissivity
        scalar hRod_;        // h_r  rod <-> fluid      [W/m2/K]
        scalar hCru_;        // h_c  fluid <-> crucible [W/m2/K]
        // hRod_ and hCru_ are the CONSTANT values (keywords
        // hConvRodFluid / hConvFluidWall). They are used only when no
        // time table is given; the values actually used at the
        // current time step are hRodNow_ and hCruNow_ (see below).
        scalar emis_;        // emissivity
        // emis_ is the CONSTANT value (keyword emissivity),
        // used only when no emissivitySeries is given; the value
        // used at the current time step is emisNow_ (see below).

        //- Options
        Switch crucible_;    // crucible reservoir on/off
        word   gasScope_;    // "shared" or "local"
        //- Optional patch-name list for "shared" aggregation. When set, the
        //  shared rod area/temperature are summed over patches whose NAME
        //  matches this list instead of over patches whose BC type is
        //  timeDependentLumpedFluidSink. Needed when the BC is nested inside a wrapper
        //  (e.g. timeSequence) that masks the type. Empty -> type-based.
        List<wordRe> sinkPatches_;
        scalar wedge_;       // full-circle / wedge-slice factor for A_r

        // Nature of the fluid, read from the keyword "fluid":
        // "gas" or "liquid" (checked in the constructor).
        word fluid_;

        // Shortcut computed once from fluid_: true for "liquid".
        bool isLiquid_;

        // If true, print one line per time step with the lumped state.
        Switch writeLog_;

        //- Fluid nature & fill state
        scalar xH2O_;        // H2O mole fraction (used in gas mode only)
        scalar Vgas_;        // m3, volume of the fluid (gas OR liquid)
        scalar P0_;          // Pa, fill pressure at initialTemperature
        scalar Tg0_;         // K, initial fluid (and crucible) temperature

        //- Crucible material + geometry
        scalar rhoC_, cpC_, rIn_, rOut_, hgt_;

        //- Fixed radiative sink used only when crucible is off
        scalar Twall_;

        //- Derived constants
        scalar Mmix_, Rs_, mGas_, Ac_, mwcw_;

        // Derived constants of the liquid mode (zero in gas mode):
        scalar rhoL0_;       // liquid density at start, rho(T0, p(t_start)) [kg/m3]
        scalar mLiq_;        // liquid mass m_l = rhoL0_ * V [kg]. Written to
                             // the field file ("liquidMass") and read back on
                             // a restart, so that it is never recomputed
                             // with another pressure or temperature.

        //- Evolving lumped state (persisted for restart)
        scalar Tg_, Tc_, tPrev_;

        // Imposed liquid pressure (liquid mode only), EITHER a constant
        // value (liquidPressure_) OR a time table (liquidPressureSeries_,
        // built from the sub-dictionary liquidPressureDict_). The table
        // is used when liquidPressureDict_ is not empty.
        scalar liquidPressure_;              // [Pa], constant value
        dictionary liquidPressureDict_;      // copy of liquidPressureSeries { }
        typedef Function1Types::Table<scalar> Table;
        autoPtr<Table> liquidPressureSeries_; // table built from the dictionary

        // Optional time tables of the two convective coefficients,
        // stored exactly like the liquid pressure table above: a copy
        // of the sub-dictionary (empty if the coefficient is constant)
        // and the Table built from it.
        dictionary hRodDict_;                 // copy of hConvRodFluidSeries { }
        dictionary hCruDict_;                 // copy of hConvFluidWallSeries { }
        autoPtr<Table> hRodSeries_;           // h_r(t) table, or nullptr
        autoPtr<Table> hCruSeries_;           // h_c(t) table, or nullptr

        // Coefficients used at the current time step [W/m2/K]:
        // the table value at the current time if a table is given,
        // otherwise the constant hRod_ / hCru_. Set by updateHTC()
        // once per call of updateCoeffs(), BEFORE the lumped step, so
        // that the lumped step and the face Robin condition use the
        // same value.
        scalar hRodNow_;
        scalar hCruNow_;

        // Optional time table of the emissivity, stored like the h
        // tables (copy of the sub-dictionary, empty if constant, and
        // the Table built from it), and the value used at the
        // current time step, set by updateHTC() with h_r and h_c.
        dictionary emisDict_;                 // copy of emissivitySeries { }
        autoPtr<Table> emisSeries_;           // eps(t) table, or nullptr
        scalar emisNow_;                      // eps used at this step [-]

        // Model of each coefficient: "input" (constant or table,
        // as above) or "churchillChu" (computed by the BC).
        word hRodModel_;                      // hConvRodFluidModel
        word hCruModel_;                      // hConvFluidWallModel
        bool hRodCC_;                         // hRodModel_ == churchillChu
        bool hCruCC_;                         // hCruModel_ == churchillChu
        // Settings of the correlation (sub-dictionary churchillChu)
        word   ccForm_;                       // "laminar" or "allRa"
        word   ccProps_;                      // "film" or "bulk"
        scalar ccLengthRod_;                  // L for the rod [m]
        scalar ccLengthWall_;                 // L for the crucible / wall [m]
        word   ccCurv_;                       // curvature factor: none | cebeci
        scalar ccDiam_;                       // cladding diameter of the factor [m]
        // Per-face h_r of this patch [W/m2/K] and the inputs used to
        // compute it (face temperatures, water temperature,
        // pressure), all from the start of the current step. Written
        // to the time directories for verification.
        scalarField hRodFace_;
        scalarField TbForH_;
        scalar TfForH_;
        scalar pForH_;
        bool   hRodFaceSet_;                  // hRodFace_ computed at least once
        // Diagnostics of the last evaluation (sink group)
        scalar RaRodMin_, RaRodMax_, hRodMin_, hRodMax_, RaWall_;
        label  nFacesRaAbove_;                // faces with Ra > 1e9 (laminar)
        // Create the output field hRodFluid (keyword writeHField)
        Switch writeHField_;
        // Nucleate boiling (keyword boilingModel, Csf)
        word   boilingModel_;                 // "none" or "Rohsenow"
        bool   boilingNB_;                    // boilingModel_ == Rohsenow
        scalar Csf_;                          // Rohsenow surface-fluid constant
        // Per-face values of this patch at the start of the step
        scalarField nbFace_;                  // 1 boiling, 0 free convection
        scalarField qNBFace_;                 // Rohsenow flux [W/m2] (0 if T <= Tsat)
        scalarField HFace_;                   // H used in the Robin condition [W/m2/K]
        scalarField T0Face_;                  // sink temperature of the Robin condition [K]
        scalarField hOutFace_;                // effective h = q/(T - T_f) (output) [W/m2/K]
        // Diagnostics of the last evaluation (sink group)
        label  nFacesNB_;
        scalar qNBMax_, qCHFsat_;
        // Gamma heating of the water (sub-dictionary gammaHeating)
        bool   gammaOn_;                      // gammaHeating present
        scalar pcfFluid_;                     // power coupling factor [W/(MW cm3)]
        dictionary gammaPowerDict_;           // copy of gammaHeating/reactorPowerSeries
        autoPtr<Table> gammaPowerSeries_;     // reactor power P(t) [MW]
        scalar PgammaStep_;                   // mean reactor power over the last step [MW]
        scalar QgammaStep_;                   // power deposited in the water [W]
        // TC rings declared one by one (sub-dictionary ringCorrection)
        bool       ringOn_;                   // ringCorrection present
        scalar     ringHFactor_;              // factor on h_CC of the ring faces (default 1)
        word       ringShoulder_;             // "width" or "height": L of the shoulders
        scalar     ringTol_;                  // tolerance of the face classification [m]
        wordList   ringName_;                 // name of every ring (log)
        scalarList ringRIn_, ringROut_;       // inner (cladding) and outer radius [m]
        scalarList ringZLo_, ringZHi_;        // bottom and top of the collar [m]
        labelList  ringNOuter_, ringNLow_, ringNUp_;  // faces found per ring (sink group, last step)
        bool       ringReported_;             // geometry already printed in the log
        // ring index and kind of every boundary face, classified once on the
        // geometry of the first evaluation (start of the run): the
        // classification does not follow a later deformation of the mesh
        bool              ringCached_;
        List<labelList>   ringIdxCache_, ringKindCache_;   // per patch, per face
        label      nRingFaces_;               // ring faces in the sink group (last step)
        // Emissivity from the oxide thickness (sub-dictionary emissivityOxide)
        bool       emisOxOn_;                 // emissivityOxide present
        dictionary emisOxDict_;               // copy of emissivityOxide { }
        autoPtr<Table> emisOxTable_;          // eps(S), S oxide thickness [m]
        word       oxideFieldName_;           // surfaceScalarField of S (default oxideThickness)
        scalar     emisOxSig_;                // sum of the table points (shared-mode signature)
        scalar     EA_, EAT4_;                // sum eps_i A_i [m2], sum eps_i A_i T_i^4 [m2 K4] (group, full circle)
        scalar     emisOxMin_, emisOxMax_;    // min / max face emissivity of the group (last step)
        scalar     oxMean_, oxMax_;           // area mean / max S of the group (last step) [m]
        scalarField oxFace_;                  // S of the faces of this patch at the last evaluation [m]

        // Index of the first patch included in the aggregation.
        // Used only so that, in "shared" mode, the log line is printed
        // by ONE patch instead of by every patch of the shared group.
        label firstSinkPatch_;

        //- Working fields for the flux (as in the base sink BC)
        scalarField H_, emissivity_, T0conv_, T0rad_, T0eff_, alpha_;


    // Private Member Functions

        //- Fill the derived constants from the inputs
        void deriveConstants();

        //- Constant-volume specific heat of the Ar/H2O mixture [J/kg/K]
        scalar cvGas(const scalar T) const;

        // Heat capacity C_f of the fluid node [J/K] at temperature T.
        // gas    : mGas_ * cvGas(T)
        // liquid : mLiq_ * c_p,IF97(T, p(t))
        scalar fluidHeatCapacity(const scalar T) const;

        // Liquid mode: build liquidPressureSeries_ from
        // liquidPressureDict_ (does nothing if the dictionary is empty).
        // Called by every constructor, so that copies of the BC keep the
        // table.
        void buildPressureSeries();

        // Build hRodSeries_ / hCruSeries_ from hRodDict_ / hCruDict_
        // (a table is built only if its dictionary is not empty).
        // Called by every constructor, like buildPressureSeries().
        void buildHTCSeries();

        // Build emisSeries_ from emisDict_ (nothing if empty) and
        // check that every emissivity value lies in [0, 1].
        // Called by every constructor, like buildHTCSeries().
        void buildEmissivitySeries();

        // Build gammaPowerSeries_ from gammaPowerDict_ (nothing if
        // empty). Called by every constructor, like buildPressureSeries().
        void buildGammaSeries();

        // Build emisOxTable_ from emisOxDict_ (nothing if empty),
        // check S >= 0 increasing and eps in [0, 1]. Called by every
        // constructor, like buildGammaSeries().
        void buildEmissivityOxideTable();

        // Boundary values of the oxide thickness field on patch
        // patchi [m]; stops the run if the field does not exist.
        const scalarField& oxideOnPatch(const label patchi) const;

        // Emissivity for an oxide thickness S [m]
        scalar emissivityOfOxide(const scalar S) const
        {
            return emisOxTable_->value(S);
        }

        // Ring of a face centre c: index k of the ring (-1 if the
        // face belongs to no ring, always -1 without ringCorrection)
        // and kind (1 outer face, 2 lower shoulder, 3 upper shoulder).
        label ringFace(const vector& c, label& kind) const;

        // Churchill-Chu length of a ring face of kind 'kind' in ring k [m]
        scalar ringLength(const label k, const label kind) const;

        // Churchill-Chu length of the face with centre c [m]:
        // its ring length, or lengthRod outside the rings.
        // k and kind returned as in ringFace().
        scalar faceLengthCC(const vector& c, label& k, label& kind) const;

        // Classify every boundary face once (ringIdxCache_,
        // ringKindCache_); nothing if already done or no rings.
        void buildRingCache();

        // Length of face i of patch patchi from the cached
        // classification (from the current face centre c if the
        // cache is not built yet). k and kind as in ringFace().
        scalar faceLengthAt(const label patchi, const label i, const vector& c,
                            label& k, label& kind) const;

        // Water saturation temperature at the current pressure [K]
        // (critical temperature above the critical pressure).
        scalar TsatNow() const;

        // Churchill-Chu coefficient between a wall at Tw and the
        // water at Tf, length L, at the current pressure [W/m2/K].
        // Ra is returned through the last argument. Gas mode: Ar-H2O
        // properties at the sealed-gas pressure; rodFace: cladding face
        // (curvature factor).
        scalar ccH(const scalar Tw, const scalar Tf, const scalar L,
                   scalar& Ra, const bool rodFace = false) const;

        // Sealed-capsule gas pressure m_gas R_s T_f / V [Pa]
        scalar gasPressure() const;

        // Pressure of the correlation: liquid p(t) or gasPressure()
        scalar ccPressure() const;

        // Per-face h_r of THIS patch from its current face
        // temperatures (used when the lumped step is not taken,
        // e.g. the first call after a restart).
        void computeOwnFaceH();

        // Current time in user units, the argument of the tables.
        scalar userTime() const;

        // Set hRodNow_, hCruNow_ and emisNow_ for the current time.
        void updateHTC();

        // gasScope shared: stop the run if another patch of the
        // group has different h_r, h_c or emissivity at the current time.
        void checkSharedHTC() const;

        // Liquid mode: compare the fluid and maximum wall temperatures
        // with Tsat(p(t)) and issue the saturation warnings.
        void checkSaturation(const scalar TwallMax) const;

        //- Area-weighted rod temperature, <T^4>, full-circle area
        //  A_r, and maximum wall temperature TrodMax (used by the
        //  liquid-mode boiling warning). Not const because it records
        //  firstSinkPatch_.
        void aggregate(scalar& Ar, scalar& Trod, scalar& Trod4, scalar& TrodMax);

        // Same loop, with the per-face Churchill-Chu h_r: returns
        // HRA = sum_i h_i A_i [W/K] and HRAT = sum_i h_i A_i T_i [W]
        // over the sink group (wedge factor applied), and fills
        // hRodFace_, TbForH_ for the faces of this patch.
        void aggregateCC(scalar& HRA, scalar& HRAT);

        // Create the volScalarField hRodFluid in the mesh registry
        // if it does not exist yet (writeHField on).
        void createHField() const;

        // Copy H_ (h_r used on the faces of this patch) into the
        // patch values of hRodFluid, if that field exists.
        void updateHField() const;

        // Free-convection or boiling treatment of one face: from
        // the face temperature Tw, the water temperature Tf, the
        // Churchill-Chu coefficient hCC and the saturation
        // properties, returns whether the face boils, q_NB, the H
        // and sink temperature of the Robin condition and the
        // effective h.
        void faceNB
        (
            const scalar Tw, const scalar Tf, const scalar hCC,
            const rohsenow::SatProperties& S,
            bool& nb, scalar& qnb, scalar& Hr, scalar& T0r, scalar& hOut
        ) const;

        // Saturation properties at the current pressure (IF97),
        // with a clear error if IF97 fails.
        rohsenow::SatProperties satNow() const;

        //- Advance Tg_, Tc_ one step (backward-Euler, explicit radiation)
        // The rod-fluid conductance HRA [W/K] and the term HRAT [W]
        // (HRA*<T_rod> for an imposed h, sum_i h_i A_i T_i for the
        // correlation) are passed by the caller.
        void integrateStep(const scalar Ar, const scalar HRA,
                           const scalar HRAT, const scalar Trod4,
                           const scalar dt);


public:

    //- Runtime type information
    TypeName("timeDependentLumpedFluidSink");


    // Constructors
        timeDependentLumpedFluidSinkFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        timeDependentLumpedFluidSinkFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        timeDependentLumpedFluidSinkFvPatchScalarField
        (
            const timeDependentLumpedFluidSinkFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&,
            const bool mappingRequired=true
        );

        timeDependentLumpedFluidSinkFvPatchScalarField
        (
            const timeDependentLumpedFluidSinkFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        virtual tmp<fvPatchScalarField> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return tmp<fvPatchScalarField>
            (
                new timeDependentLumpedFluidSinkFvPatchScalarField(*this, iF)
            );
        }


    // Member functions

        virtual bool fixesValue() const
        {
            return true;
        }

        //- Current lumped FLUID temperature [K] (gas or liquid)
        scalar Tgas() const
        {
            return Tg_;
        }

        //- Current lumped crucible temperature [K] (for output function objects)
        scalar Tcrucible() const
        {
            return Tc_;
        }

        // Liquid pressure [Pa] at the current time: the table value if
        // liquidPressureSeries is given, otherwise the constant
        // liquidPressure. In gas mode it returns the fill pressure.
        scalar fluidPressure() const;

        // Convective coefficients used at the current time step
        // [W/m2/K] (for the log and the function object
        // lumpedFluidSinkState).
        scalar hRodFluid() const
        {
            return hRodNow_;
        }
        scalar hFluidWall() const
        {
            return hCruNow_;
        }

        // h_r and h_c at a given user time t [W/m2/K]: table value
        // if a table is given, otherwise the constant.
        scalar hRodFluidAt(const scalar t) const;
        scalar hFluidWallAt(const scalar t) const;

        // Emissivity used at the current time step [-] (for the
        // log and lumpedFluidSinkState), and at a given user time t
        // (table value if a table is given, otherwise the constant).
        scalar emissivityNow() const
        {
            return emisNow_;
        }
        scalar emissivityAt(const scalar t) const;

        // Signature of the h models (model names, form, lengths),
        // used by the shared-mode check: every patch of a group
        // must use the same models.
        word modelSignature() const;

        // True if the fluid is liquid water.
        bool isLiquid() const
        {
            return isLiquid_;
        }

        // Liquid mass [kg] (0 in gas mode)
        scalar liquidMass() const
        {
            return mLiq_;
        }

        // Saturation temperature [K] at the current liquid pressure,
        // IAPWS-IF97 Eq. (31). Returns -1 in gas mode and when the
        // pressure is above the critical pressure (no saturation).
        // Used by the function object lumpedFluidSinkState. Defined in
        // the .C file so that IF97.H is included in one compiled file of
        // the library only.
        scalar saturationTemperature() const;

        virtual void autoMap(const fvPatchFieldMapper&);
        virtual void rmap(const fvPatchScalarField&, const labelList&);

        virtual void updateCoeffs();

        virtual void evaluate
        (
            const Pstream::commsTypes commsType=Pstream::commsTypes::blocking
        );

        virtual tmp<Field<scalar>> valueInternalCoeffs(const tmp<scalarField>&) const;
        virtual tmp<Field<scalar>> valueBoundaryCoeffs(const tmp<scalarField>&) const;
        virtual tmp<Field<scalar>> gradientInternalCoeffs() const;
        virtual tmp<Field<scalar>> gradientBoundaryCoeffs() const;

        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

#endif

// ************************************************************************* //
