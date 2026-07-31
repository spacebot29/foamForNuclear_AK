"""

"""
#==============================================================================*
# Imports

import sys

from matplotlib import pyplot as plt
import numpy as np
import tabulate

import foamForNuclear as ffn


#==============================================================================*
# Functions

def analyticalSolution(t, t0, gain, timeConstant):
    return(gain * timeConstant * (np.exp(-t0/timeConstant) - np.exp(-t/timeConstant)))


#==============================================================================*
# Main

if __name__ == "__main__":
    isTest = False

    if (len(sys.argv) == 2):
        isTest = bool(sys.argv[1])

    model = ffn.Case()
    model.settings.application = "GeN-Foam"

    log = model.get_parameters_from_log(
        parameters=[
            ("input", "Output: firstOrder_y = ", 3),
            ("output", "Output: integrator_y = ", 3),
        ]
    )

    funcTh = lambda t: analyticalSolution(t, log['time'][0], 1, 2)

    if (isTest):

        expectedValue = funcTh(10)
        simulatedValue = log['output'][-1]

        targetRelErr = 1e-5
        relError = abs(expectedValue-simulatedValue)/expectedValue

        print(f"Output with {targetRelErr} relative error")

        print(tabulate.tabulate(
            [
                ["Output", simulatedValue, expectedValue, relError]
            ],
            headers=["Simulated", "Expected", "Rel. err."],
            tablefmt="pipe"
        ))

        if (relError <= targetRelErr):
            sys.exit(0)
        else:
            sys.exit(1)

    else:
        fig, ax = plt.subplots(figsize=(5, 4), dpi=200)
        ax.plot(log['time'], log['input'], label="Input")
        ax.plot(log['time'], log['output'], label="Integrator")
        ax.plot(log['time'], [funcTh(t) for t in log['time']], label="Analytic", ls=':')
        ax.axhline(2, ls='--', color='tab:gray')
        ax.set_xlabel("Time [s]")
        ax.set_ylim(0)
        ax.legend()

        fig.tight_layout()
        fig.savefig("fig_results_integrator.png")
        plt.close()


#==============================================================================*