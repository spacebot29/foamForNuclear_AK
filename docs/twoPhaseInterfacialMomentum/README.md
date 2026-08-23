# Two-phase flow models

This directory documents the generic Euler-Euler two-phase flow
closures implemented in foamForNuclear.

The implementation is intentionally application-independent. No
reactor- or facility-specific physics is included in these models.

## Interfacial momentum framework

For a fluid-fluid pair, the interfacial momentum transfer is decomposed as

    M12 =
        Mdrag
      + Mlift
      + MturbulentDispersion
      + MwallLubrication
      + MvirtualMass

The explicit non-drag contributions are runtime selectable and are
assembled with equal and opposite signs in the two phase momentum
equations.

Available generic models include:

### Drag

- Schiller-Naumann
- TomiyamaModerate
  - implements the Tomiyama slightly-contaminated single-bubble
    drag correlation
- Ishii-Zuber

For models explicitly supporting a conventional drag coefficient,
the `standardDispersed` formulation uses

    Kd = 3/4 alpha_d rho_c Cd |Ud-Uc| / d_b

while the historical foamForNuclear drag convention remains available
through the `legacy` formulation.

### Lift

- constant lift coefficient (`constantLift`)
- Shaver-Podowski near-wall lift correction
- Tomiyama lift

### Turbulent dispersion

- Burns
- logarithmic FAD formulation
- Lopez de Bertodano

The Burns and logarithmic implementations represent algebraically
equivalent forms of the Favre-averaged-drag turbulent-dispersion
closure away from volume-fraction regularization.

### Wall treatment

- Lubchenko wall lubrication

The current Lubchenko implementation is coupled to the logarithmic
turbulent-dispersion model and the Shaver-Podowski near-wall lift
correction.

### Two-phase turbulence

- RNGkEpsilonSato
- TchenSimonin

`RNGkEpsilonSato` augments the continuous-liquid RNG k-epsilon
eddy viscosity with the Sato bubble-induced contribution.

`TchenSimonin` provides an algebraic dispersed-phase turbulence
response model including finite response time and crossing-trajectory
effects.

## Numerical safeguards

Some closures require numerical safeguards such as lower bounds on
phase fraction, bubble diameter, turbulent kinetic energy, dissipation,
or response time. These safeguards are numerical regularizations and
must not be interpreted as extensions of the physical applicability
of the underlying closure.

## Applicability

Physical assumptions, correlation domains, experimental envelopes and
implementation-specific restrictions are summarized in:

    applicability.md

The distinction between

- mathematical/implemented correlation domain,
- experimental calibration or comparison range,
- and foamForNuclear verification/validation range

must be preserved when using these models.

## References

Primary references include:

- Ishii, M. and Zuber, N. (1979),
  "Drag coefficient and relative velocity in bubbly, droplet or
  particulate flows", AIChE Journal 25(5), 843-855.
  DOI: 10.1002/aic.690250513.

- Tomiyama, A., Kataoka, I., Zun, I. and Sakaguchi, T. (1998),
  "Drag Coefficients of Single Bubbles under Normal and Micro Gravity
  Conditions", JSME International Journal Series B 41(2), 472-479.
  DOI: 10.1299/jsmeb.41.472.

- Tomiyama, A., Tamai, H., Zun, I. and Hosokawa, S. (2002),
  "Transverse migration of single bubbles in simple shear flows",
  Chemical Engineering Science 57(11), 1849-1858.
  DOI: 10.1016/S0009-2509(02)00085-4.

- Shaver, D.R. and Podowski, M.Z. (2015),
  "Modeling of Interfacial Forces for Bubbly Flows in Subcooled
  Boiling Conditions", ANS Winter Meeting.

- Burns, A.D., Frank, T., Hamill, I. and Shi, J.-M. (2004),
  "The Favre Averaged Drag Model for Turbulent Dispersion in Eulerian
  Multi-Phase Flows".

- Lopez de Bertodano, M.A. (1992),
  "Turbulent bubbly two-phase flow in a triangular duct",
  Ph.D. Thesis, Rensselaer Polytechnic Institute, Troy, New York.

- Lopez de Bertodano, M.A. (1998),
  "Two fluid model for two-phase turbulent jets",
  Nuclear Engineering and Design 179(1), 65-74.
  DOI: 10.1016/S0029-5493(97)00244-6.

- Lubchenko, N., Magolan, B., Sugrue, R. and Baglietto, E. (2018),
  "A more fundamental wall lubrication force from turbulent dispersion
  regularization for multiphase CFD applications",
  International Journal of Multiphase Flow 98, 36-44.

- Sato, Y. and Sekoguchi, K. (1975),
  "Liquid velocity distribution in two-phase bubble flow",
  International Journal of Multiphase Flow 2(1), 79-95.
  DOI: 10.1016/0301-9322(75)90030-0.

- Sato, Y., Sadatomi, M. and Sekoguchi, K. (1981),
  "Momentum and heat transfer in two-phase bubble flow - I. Theory",
  International Journal of Multiphase Flow 7(2), 167-177.
  DOI: 10.1016/0301-9322(81)90003-3.

- Tchen, C.M. (1947),
  "Mean Value and Correlation Problems connected with the Motion of
  Small Particles suspended in a turbulent fluid".

- Simonin, O., Deutsch, E. and Minier, J.-P. (1993),
  "Eulerian prediction of the fluid/particle correlated motion in
  turbulent two-phase flows",
  Applied Scientific Research 51, 275-283.
  DOI: 10.1007/BF01082549.

- Viollet, P.L. and Simonin, O. (1994),
  "Modelling Dispersed Two-Phase Flows: Closure, Validation and
  Software Development",
  Applied Mechanics Reviews 47(6S), S80-S84.
  DOI: 10.1115/1.3124445.
