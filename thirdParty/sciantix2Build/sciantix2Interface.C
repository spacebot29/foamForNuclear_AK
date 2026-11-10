#include "sciantix2Interface.H"

#include "Initialization.h"
#include "MainVariables.h"
#include "Simulation.h"

static_assert(SCIANTIX2_N_OPTIONS == SCIANTIX_OPTIONS_SIZE, "options size");
static_assert(SCIANTIX2_N_HISTORY == SCIANTIX_HISTORY_SIZE, "history size");
static_assert(SCIANTIX2_N_VARIABLES == SCIANTIX_VARIABLES_SIZE, "variables size");
static_assert
(
    SCIANTIX2_N_SCALING_FACTORS == SCIANTIX_SCALING_FACTORS_SIZE,
    "scaling factors size"
);
static_assert(SCIANTIX2_N_MODES == N_DIFFUSION_MODES, "number of modes");
static_assert(SCIANTIX2_N_MODE_BLOCKS == N_MODE_BLOCKS, "number of mode blocks");
static_assert
(
    SCIANTIX2_N_THERMOCHEMISTRY == SCIANTIX_THERMOCHEMISTRY_SIZE,
    "thermochemistry size"
);

void sciantix2_initialize
(
    double history[],
    double variables[],
    double modes[],
    double thermochemistry[]
)
{
    // OFFBEAT sets the history at every call: these are placeholders
    const std::vector<double> zero(1, 0.0);

    Initialization
    (
        history, variables, modes, thermochemistry,
        zero, zero, zero, zero, zero, zero
    );
}

void sciantix2_call
(
    int options[],
    double history[],
    double variables[],
    double scalingFactors[],
    double modes[],
    double thermochemistry[]
)
{
    Simulation* simulation = Simulation::getInstance();

    simulation->initialize
    (
        options, history, variables, scalingFactors, modes, thermochemistry,
        nullptr
    );
    simulation->execute();
    simulation->update(variables, modes, thermochemistry);
}
