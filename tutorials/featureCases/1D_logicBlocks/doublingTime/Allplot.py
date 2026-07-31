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
            ("input", "Input:  input_u =", 3),
            ("output", "Output: doublingTime_y = ", 3),
        ]
    )

    if (isTest):

        expectedValue = np.log(2) * 0.001 / np.log(15 / 14.9995)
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
        ax.plot(log['time'], log['output'], label="Doubling time")
        ax.set_xlabel("Time [s]")
        ax.set_ylim((0, 30))
        ax.legend()

        fig.tight_layout()
        fig.savefig("fig_results_doublingTime.png")
        plt.close()


#==============================================================================*