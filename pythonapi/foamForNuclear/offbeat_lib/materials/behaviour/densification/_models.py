from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class Densification(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Empirical(Densification):
    TYPE: ClassVar[str] = "empirical"
    burnupName: str = "Bu"
    # Optional override – None means “use baseProperties / C++ default”
    densityFraction: float | int | None = None
    densificationDensityChange: float | int
    densificationTimeConstant: float | int

 
@offbeat_define
class UO2Frapcon(Densification):
    TYPE: ClassVar[str] = "UO2Frapcon"
    burnupName: str = "Bu"
    # Optional override – None means “use baseProperties / C++ default”
    densityFraction: float | int | None = None
    resinteringDensityChange: float | int
    Tsintering: float | int = 1800
    par1: float | int = 22.2
    par2: float | int = 1453
    par3: float | int = 66.6
    par4: float | int = 2.0
    par5: float | int = 35.0
    par6: float | int = 3.0