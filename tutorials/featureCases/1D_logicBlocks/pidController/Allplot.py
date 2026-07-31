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

def analyticalSolution(t, gain, Ti, Td, timeConstant, targetValue):
    return(gain * targetValue * (timeConstant/Ti + (1 - timeConstant/Ti - Td/timeConstant) * np.exp(-t / timeConstant)))


def analyticFirstOrder(t, gain, timeConstant):
    return(gain * (1 - np.exp(-t / timeConstant)))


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
            ("input", "Output: input_u =", 3),
            ("output_pid", "Output: pidController_y = ", 3),
            ("output_firstOrder", "Output: firstOrder_y = ", 3),
        ]
    )

    funcTh = lambda t: analyticalSolution(t, 2, 6, 0.1, 3, 10)
    funcInput = lambda t: analyticFirstOrder(t, 10, 3)

    if (isTest):
        expectedValue = funcTh(10)
        simulatedValue = log['output_pid'][-1]

        targetRelErr = 1e-4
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
        ax.plot(log['time'], log['output_pid'], label="Output PID")
        ax.plot(log['time'], log['output_firstOrder'], label="Output 1st order")
        ax.plot(log['time'], [funcTh(t) for t in log['time']], label="Analytic PID", ls=':')
        ax.plot(log['time'], [funcInput(t) for t in log['time']], label="Analytic 1st order", ls=':')
        ax.axhline(10, ls='--', color='tab:gray')
        ax.set_xlabel("Time [s]")
        ax.set_ylim(0)
        ax.legend()

        fig.tight_layout()
        fig.savefig("fig_results_pidController.png")
        plt.close()


#==============================================================================*