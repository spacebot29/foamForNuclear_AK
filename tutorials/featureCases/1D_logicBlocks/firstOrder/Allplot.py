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

def analyticalSolution(t, gain, timeConstant):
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
            ("input", "Input:  input =", 3),
            ("output", "Output: firstOrder_y = ", 3),
        ]
    )

    funcTh = lambda t: analyticalSolution(t, 0.5, 2)

    if (isTest):

        expectedValue = funcTh(log['time'][-1])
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
        error = [100*abs(exp-funcTh(t))/exp for t, exp in zip(log['time'], log['output'])]

        fig, (ax, axError) = plt.subplots(figsize=(5, 4), dpi=200, nrows=2)
        ax.plot(log['time'], log['input'], label="Input")
        ax.plot(log['time'], log['output'], label="Output")
        ax.plot(log['time'], [funcTh(t) for t in log['time']], label="Analytical", ls=':')
        ax.axhline(0.5, ls='--', color='tab:gray')
        ax.set_xlabel("Time [s]")
        ax.set_ylim(0)
        ax.legend()

        axError.plot(log['time'], error)
        axError.set_xlabel("Time [s]")
        axError.set_ylabel("Rel. err. [%]")
        axError.set_yscale('log')

        fig.tight_layout()
        fig.savefig("fig_results_firstOrder.png")
        plt.close()


#==============================================================================*