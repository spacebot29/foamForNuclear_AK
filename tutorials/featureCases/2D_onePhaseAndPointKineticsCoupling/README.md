# 2D 1-phase & Point-Kinetics Coupling

Tags: [![badge](https://img.shields.io/badge/ThermalHydraulics-onePhase-blue.svg)]() [![badge](https://img.shields.io/badge/Neutronics-pointKinetics-blue.svg)]() [![badge](https://img.shields.io/badge/Multiphysics-looseCoupling-orange.svg)]()


## Description

This is a simplified test-case for the pointKinetics neutronics model.
It consists of a 2-D square domain consisting of a single cellZone containing
fuel. A coolant (properties ~ sodium) flows from the bottom of the domain to
the top. Cross-sections have been arbitrarily chosen so to obtain a critical
system in 2 groups. They are used in an initial steady-state diffusion
calculation to obtain the power shape to be used in the point kinetics
transient calculations. In case an initial diffusion calculation is not
performed, the point kinetic solver will assume a spatially uniform power.

Three transients are simulated:

-   0.2$ reactivity insertion with the only feedback being fuel temperature,
    with the feedback set a -0.3 pcm/K (arbitrary);

-   like the transient above, but including the feedback from an assumed
    driveline expansion. The control rod reactivity map (`constant/neutroRegion/
    nuclearData`) is arbitrarily set to 100 pcm/cm (more than one
    order of magnitude higher than realistic values, used here only for feature
    demonstration purposes). The absolute driveline expansion coefficient
    is assumed to be 8e-5 m/K (`expansionCoefficient` of the term `driveline`
    in the `reactivityFeedback` block of `nuclearData`; the Allrun sets it to
    0 in the other two transients). The
    driveline temperature is the flux-weighted `TStruct` of the neutronics
    region, which this transient maps from the coolant temperature `T`;

- like the first transient, but with time dependent insertion of reactivity
  from Boron (removal). This reactivity profile is specified in nuclearData

In both transients, the time steps are adjusted so to keep a power change of
~ 1% per time step.


## How to run

Use `./Allclean` to remove previous results, if any. Use `./Allrun` to
automatically run the steady state, the transient without driveline expansion
and the transient with driveline expansion. All the results of interest are
summarized in the log files, namely `steadyState.log`,
`transientNoDriveline.log` and `transientWithDriveline.log`.

To plot the results in terms of time-dependence of the power, total reactivity
and fuel temperature of the two transient cases, simply run
```bash
python plot.py transientNoDriveline.log transientWithDriveline.log
```

It requires matplotlib to plot results (tested with Python 2.7 and 3.6).


## Short discussion

The prompt jump (i.e. the height of the first power plateau) agrees with
expected theoretical results. A 0.2$ reactivity insertion should lead to an
absolute jump magnitude of ~ 1/(1-0.8) = 1.25, which agrees with the variation
of power from 1e7 to 1.25e7 W. Please note that the theoretical prompt jump
results are however derived under some assumption (e.g. 1 delayed group), and
will not be exactly reproduced by the code for obvious reasons. After the
prompt jump, the power rise is governed by precursor increase. However, shortly
after, the time scales are compatible with fuel and driveline heat-up scales,
so that negative reactivity effects kick in. The interplay between power, fuel
temperature and driveline expansion and change in precursor population is what
ultimately shapes the power profile. In the case with driveline feedbacks, the
driveline reactivity reaches about -9 pcm after 5 s and -18 pcm at 200 s, and
the power levels off at about 1.32-1.37e7 W, while in the one without it keeps
rising, to about 1.53e7 W at 200 s, and does not reach a steady state within
the transient time scale. However it will, as the total reactivity approaches
0 as the fuel slowly heats up.

--------------------------------------------------------------------------------

## Notes on the input files

-   constant/neutroRegion/reactorState. This file is only used to specify the
    initial power, external reactivity and, if applicable, initial precursor
    concentrations (expressed in W for consistency with the pointKinetic
    equation being solved for reactor power rather than neutron density).
    The initial precursor concentrations can be specified via the
    precursorPowers keyword. If not found, precursor concentration are
    initialized so to be in equilibrium with the starting conditions (i.e.
    a steady state is assumed).

-   constant/neutroRegion/nuclearData. The pointKinetics-related keywords that
    can be specified are below. The reactivity terms are given in the block
    `reactivityFeedback`; cases written with the flat keywords of earlier
    versions (`feedbackCoeffTFuel`, `absoluteDrivelineExpansionCoeff` and the
    others) still work. The point-kinetics page of the user guide lists all
    the keywords.

```cpp
//- Prompt generation time [s], REQUIRED
promptGenerationTime 1e-06;

//- Delayed neutron fraction by group. The number of groups is deduced
//  from the length of this list, REQUIRED
Beta
(
    7.2315e-05
    0.000609661
    0.000471181
    0.00118907
    0.000445487
    9.58515e-05
);

//- Delayed neutron decay constants by group [1/s]. Same length as Beta,
//  REQUIRED
lambda
(
    0.0125371
    0.0300828
    0.109879
    0.325484
    1.3036
    9.51817
);

//- Reactivity terms, summed in the order written, after the terms built
//  from the flat keywords of older inputs, if any (point-kinetics page of
//  the user guide). Each term is a
//  dictionary named after the term, with a type and the keywords of the
//  type. The terms that depend on a field use its average over the
//  cellZones of zones (NOT REQUIRED, defaults to the entire mesh), weighted
//  with the square of oneGroupFlux, and its change from a reference: the
//  entry referenceKey of reactorState (NOT REQUIRED, defaults to
//  <name>Ref) if present, otherwise the average at the first time step,
//  which is then written to reactorState. A reference written by hand in
//  reactorState is imposed.
reactivityFeedback
{
    //- Reactivity imposed as a function of time: any Function1 (table,
    //  constant, ...) or, with type fmi, a value received from an FMU
    externalReactivity
    {
        type            timeProfileReactivity;
        timeProfile
        {
            type        table;
            table       table
            (
                (   0   0.0005767131    ) //- i.e. 57.67131 pcm, == 0.2*Beta
            );
        }
    }

    //- Doppler term: -coefficient*log(TFuel/TFuelRef) (law log, fast
    //  spectrum) or coefficient*(sqrt(TFuel) - sqrt(TFuelRef)) (law sqrt,
    //  thermal spectrum)
    Doppler
    {
        type            dopplerFeedback;
        field           TFuel;
        zones           ( "innerCore" "outerCore" );
        coefficient     0;
        law             log;
        referenceKey    TFuelRef;   // shared with TFuel (same field, zones)
    }

    //- Linear term: coefficient*(average - reference). This tutorial has
    //  one for each of the fields TFuel, TClad, TCool, rhoCool, TStruct and
    //  TStructMech (the structure temperature from the thermal-mechanics
    //  solver, useful in heterogeneous simulations where part of the core
    //  is a solid of the TM region)
    TFuel
    {
        type            linearFieldFeedback;
        field           TFuel;
        zones           ( "innerCore" "outerCore" );
        coefficient     -3e-06;     // 1/K
    }

    //- Control-rod driveline: the driveline expands by
    //  expansionCoefficient*(average - reference) of TStruct over its zones,
    //  and the reactivity is interpolated linearly in reactivityMap, pairs
    //  ( expansion [m] reactivity [-] ) in ascending or descending order of
    //  expansion, the end values outside the map
    driveline
    {
        type                    drivelineFeedback;
        field                   TStruct;
        zones                   ( "skirt" "driveline" );
        expansionCoefficient    8e-05;      // m/K
        reactivityMap
        (
            ( 0.1 -0.01 )
            ( 0 0 )
            ( -0.1 0.01 )
        );
        referenceKey            TDrivelineRef;
    }

    //- Boron reactivity as a function of time (transient withBoron)
    boronReactivity
    {
        type            timeProfileReactivity;
        timeProfile
        {
            type        table;
            table       table
            (
                (   100   0   )
                (   110   1e-4   )
            );
        }
    }

    //- Any other field of the neutronics region can drive a term, for
    //  example a void fraction mapped from the fluid region by regionsDict;
    //  the term creates the field when neutronics does not
    //void
    //{
    //    type            linearFieldFeedback;
    //    field           alphaVoid;
    //    coefficient     -2e-03;
    //}
}

//- Overwrite oneGroupFlux with a cellZone by cellZone value.
//  It works only if fluxes are not found in the folder, otherwise
//  they take priority. NOT REQUIRED,
initialOneGroupFluxByZone
{
    "core"      1.0;
}
```
