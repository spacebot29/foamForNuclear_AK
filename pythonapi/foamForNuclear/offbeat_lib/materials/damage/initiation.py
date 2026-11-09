"""
Crack initiation of smearedCracking (`initiation` keyword); a choice
without inputs can also be given by name, e.g. `initiation="iteration"`.
"""
from __future__ import annotations

from typing import ClassVar, Literal
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict


#: Names accepted for `initiation` as a word
InitiationName = Literal["iteration", "timeStep"]


@ffn_define
class Initiation(FoamForNuclearDict):
    """
    Base crack initiation setting, selected with `type`.
    """


@ffn_define
class Iteration(Initiation):
    """
    A cell may start cracking in any inner iteration in which its stress
    exceeds the cracking stress (default).
    """
    TYPE: ClassVar[str] = "iteration"


@ffn_define
class TimeStep(Initiation):
    """
    A cell may start cracking only in the time step after a converged time
    step that ended above the cracking stress; use with adjustTimeStep.


    Options
    -------
    maxDeltaT : scalar
        Largest time step [s] after a time step that found new cracks; the
        default sets no limit.
        (default: 1e15; required: False)

    maxOverstress : scalar
        Largest stress above the cracking stress, as a fraction of it, that
        an uncracked cell is predicted to reach in a time step.
        (default: 0.01; required: False)
    """
    TYPE: ClassVar[str] = "timeStep"
    maxDeltaT: float | int = 1e15
    maxOverstress: float | int = 0.01
