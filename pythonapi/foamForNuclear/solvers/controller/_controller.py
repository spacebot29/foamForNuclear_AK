from __future__ import annotations

import attrs as attr
from attrs import define, field, validators as v

from foamForNuclear._attrs_tools import auto_type_validator
from foamForNuclear.control_blocks._control_blocks import ControllerProperties, LogicBlock
from foamForNuclear.mesh.mesh import Mesh
from foamForNuclear.numerics._schemes import fvSchemes
from foamForNuclear.numerics._solution import fvSolution, fvSolutionSolver

from .._solvers import Solver


@define(
    slots=True,
    on_setattr=[attr.setters.convert, attr.setters.validate],
    field_transformer=auto_type_validator,
    repr=False
)
class ControllerSolver(Solver):
    """
    Controller solver parameter object.

    Parameters
    ----------
    region : str
        Name of the controller region.
    mesh : Mesh
        Mesh object (default `None`).

    Attributes
    ----------
    controllerProperties : ControllerProperties
    """
    region: str = ""
    solver: str = "controllerModel"
    mesh: Mesh | None = None

    controllerProperties: ControllerProperties = field(init=False)


    def __attrs_post_init__(self):
        super().__attrs_post_init__()

        self.controllerProperties = ControllerProperties(region=self.region)


    def add_logic_block(self, logicBlock: LogicBlock):
        """
        Shortcut to add a logic block.
        """
        self.controllerProperties.add_logic_block(logicBlock=logicBlock)


    def export_to_openfoam(self):
        self.create_folders()

        for obj in [
            self.controllerProperties,
            self.fvSolution,
            self.fvSchemes
        ]:
            obj.region = self.region

        self.controllerProperties.export_to_openfoam()

        return super().export_to_openfoam()
