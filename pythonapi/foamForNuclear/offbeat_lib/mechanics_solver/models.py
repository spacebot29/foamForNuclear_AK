# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import offbeat_define
from foamForNuclear.common import OffbeatDict

from . import multi_material

@offbeat_define
class MechanicsSubSolver(OffbeatDict):
    """
    Options
    -------
    forceSummary : bool
        Print a summary of boundary-forces at each iteration.
        (default: False; required: False)

    cylindricalStress : bool
        Creates cylindrical stress, strain and displacement fields.
        Useful for visualization and data analysis.
        (default: False; required: False)

    sphericalStress : bool
        Creates spherical stress, strain and displacement fields.
        Useful for visualization and data analysis.
        (default: False; required: False)

    RhieChowCorrection : bool
        Apply a Rhie–Chow–like correction to stabilize the momentum equation.
        (default: True; required: False)

    RhieChowScaleFactor : scalar
        Scaling factor for the Rhie–Chow correction.
        (default: 1; required: False)

    multiMaterialCorrection : dict
        Optional sub-dictionary activating a custom discretization for
        multi-material interfaces.
        (required: False)
    """
    TYPE: ClassVar[str] = 'constant'
    forceSummary: bool = False
    cylindricalStress: bool = False
    sphericalStress: bool = False
    RhieChowCorrection: bool = True
    RhieChowScaleFactor: float | int = 1.0
    multiMaterialCorrection: multi_material.MultiMaterialInterface = field(factory=lambda: multi_material.Uniform(defaultWeights=1))

Constant = MechanicsSubSolver  # alias

@offbeat_define
class LargeStrainTotLag(Constant):
    """
    Options (inherited)
    -------------------
    forceSummary : bool
        Print a summary of boundary-forces at each iteration.
        (default: False; required: False)

    cylindricalStress : bool
        Creates cylindrical stress, strain and displacement fields.
        Useful for visualization and data analysis.
        (default: False; required: False)

    sphericalStress : bool
        Creates spherical stress, strain and displacement fields.
        Useful for visualization and data analysis.
        (default: False; required: False)

    RhieChowCorrection : bool
        Apply a Rhie–Chow–like correction to stabilize the momentum equation.
        (default: True; required: False)

    RhieChowScaleFactor : scalar
        Scaling factor for the Rhie–Chow correction.
        (default: 1; required: False)

    multiMaterialCorrection : dict
        Optional sub-dictionary activating a custom discretization for
        multi-material interfaces.
        (required: False)

    Options
    -------
    strainTensor : word
        Select strain tensor definition.
        (default: 'EulerAlmansi'; required: False)
    """
    TYPE: ClassVar[str] = 'largeStrainTotLag'
    strainTensor: str = 'EulerAlmansi'

@offbeat_define
class LargeStrainUpdLag(Constant):
    """
    Options (inherited)
    -------------------
    forceSummary : bool
        Print a summary of boundary-forces at each iteration.
        (default: False; required: False)

    cylindricalStress : bool
        Creates cylindrical stress, strain and displacement fields.
        Useful for visualization and data analysis.
        (default: False; required: False)

    sphericalStress : bool
        Creates spherical stress, strain and displacement fields.
        Useful for visualization and data analysis.
        (default: False; required: False)

    RhieChowCorrection : bool
        Apply a Rhie–Chow–like correction to stabilize the momentum equation.
        (default: True; required: False)

    RhieChowScaleFactor : scalar
        Scaling factor for the Rhie–Chow correction.
        (default: 1; required: False)

    multiMaterialCorrection : dict
        Optional sub-dictionary activating a custom discretization for
        multi-material interfaces.
        (required: False)

    Options
    -------
    strainTensor : word
        Select strain tensor definition.
        (default: 'EulerAlmansi'; required: False)
    """
    TYPE: ClassVar[str] = 'largeStrainUpdLag'
    strainTensor: str = 'EulerAlmansi'

@offbeat_define
class SmallStrain(Constant):
    """
    Options (inherited)
    -------------------
    forceSummary : bool
        Print a summary of boundary-forces at each iteration.
        (default: False; required: False)

    cylindricalStress : bool
        Creates cylindrical stress, strain and displacement fields.
        Useful for visualization and data analysis.
        (default: False; required: False)

    sphericalStress : bool
        Creates spherical stress, strain and displacement fields.
        Useful for visualization and data analysis.
        (default: False; required: False)

    RhieChowCorrection : bool
        Apply a Rhie–Chow–like correction to stabilize the momentum equation.
        (default: True; required: False)

    RhieChowScaleFactor : scalar
        Scaling factor for the Rhie–Chow correction.
        (default: 1; required: False)

    multiMaterialCorrection : dict
        Optional sub-dictionary activating a custom discretization for
        multi-material interfaces.
        (required: False)
    """
    TYPE: ClassVar[str] = 'smallStrain'

@offbeat_define
class SmallStrainIncrementalUpdated(Constant):
    """
    Options (inherited)
    -------------------
    forceSummary : bool
        Print a summary of boundary-forces at each iteration.
        (default: False; required: False)

    cylindricalStress : bool
        Creates cylindrical stress, strain and displacement fields.
        Useful for visualization and data analysis.
        (default: False; required: False)

    sphericalStress : bool
        Creates spherical stress, strain and displacement fields.
        Useful for visualization and data analysis.
        (default: False; required: False)

    RhieChowCorrection : bool
        Apply a Rhie–Chow–like correction to stabilize the momentum equation.
        (default: True; required: False)

    RhieChowScaleFactor : scalar
        Scaling factor for the Rhie–Chow correction.
        (default: 1; required: False)

    multiMaterialCorrection : dict
        Optional sub-dictionary activating a custom discretization for
        multi-material interfaces.
        (required: False)

    Options
    -------
    updateMesh : bool
        Decide whether the mesh is updated at every time step.
        If false, the solver behaves as a small-strain incremental solver.
        (default: True; required: False)
    """
    TYPE: ClassVar[str] = 'smallStrainIncrementalUpdated'
    updateMesh: bool = True
