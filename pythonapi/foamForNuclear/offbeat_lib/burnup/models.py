# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import offbeat_define
from foamForNuclear.common import OffbeatDict

@offbeat_define
class Burnup(OffbeatDict):
    TYPE: ClassVar[str] = 'none'

@offbeat_define
class Constant(Burnup):
    TYPE: ClassVar[str] = 'constant'

@offbeat_define
class FromPower(Constant):
    """
    Options
    -------
    heatSourceName : str
        Name of the volumetric power density field used to compute burnup.
        By default, OFFBEAT expects the power density field to be named `Q`. This
        option might be useful when the power field is provided by an external neutronics
        solver or a custom heat source model using a different field name.
        (default: 'Q'; required: False)
    """
    TYPE: ClassVar[str] = 'fromPower'
    heatSourceName: str = 'Q'

@offbeat_define
class Lassmann(FromPower):
    """
    Options (inherited)
    -------------------
    heatSourceName : str
        Name of the volumetric power density field used to compute burnup.
        By default, OFFBEAT expects the power density field to be named `Q`. This
        option might be useful when the power field is provided by an external neutronics
        solver or a custom heat source model using a different field name.
        (default: 'Q'; required: False)

    Options
    -------
    convergencePrecision : float
        Convergence precision for the depletion iterations in the Lassmann burnup
        calculations. The suggested default is `1e-2`.
        (default: '1e-2'; required: False)
    """
    TYPE: ClassVar[str] = 'Lassmann'
    convergencePrecision: float = 1e-2

@offbeat_define
class LassmannFBR(FromPower):
    """
    Options (inherited)
    -------------------
    heatSourceName : str
        Name of the volumetric power density field used to compute burnup.
        By default, OFFBEAT expects the power density field to be named `Q`. This
        option might be useful when the power field is provided by an external neutronics
        solver or a custom heat source model using a different field name.
        (default: 'Q'; required: False)

    Options
    -------
    convergencePrecision : float
        Convergence precision for the depletion iterations in the Lassmann burnup
        calculations. The suggested default is `1e-2`.
        (default: '1e-2'; required: False)
    """
    TYPE: ClassVar[str] = 'LassmannFBR'
    convergencePrecision: float = 1e-2
