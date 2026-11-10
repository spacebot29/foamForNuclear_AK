/*---------------------------------------------------------------------------*\
Description
    Interface between OFFBEAT and SCIANTIX 2.5. This is the only part of
    libsciantix2 visible from outside, and it includes no SCIANTIX header.
\*---------------------------------------------------------------------------*/

#ifndef sciantix2Interface_H
#define sciantix2Interface_H

// Array sizes. The library checks them against SCIANTIX at compile time.
#define SCIANTIX2_N_OPTIONS 40
#define SCIANTIX2_N_HISTORY 20
#define SCIANTIX2_N_VARIABLES 300
#define SCIANTIX2_N_SCALING_FACTORS 20
#define SCIANTIX2_N_MODES 20
#define SCIANTIX2_N_MODE_BLOCKS 18
#define SCIANTIX2_N_THERMOCHEMISTRY 300

#define SCIANTIX2_API __attribute__((visibility("default")))

extern "C"
{
    //- Convert the initial conditions in variables to SCIANTIX units and
    //  project them on the diffusion modes
    SCIANTIX2_API void sciantix2_initialize
    (
        double history[],
        double variables[],
        double modes[],
        double thermochemistry[]
    );

    //- Advance one cell by one time step, without writing any output
    SCIANTIX2_API void sciantix2_call
    (
        int options[],
        double history[],
        double variables[],
        double scalingFactors[],
        double modes[],
        double thermochemistry[]
    );
}

#endif
