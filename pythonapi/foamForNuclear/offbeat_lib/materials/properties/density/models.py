from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class Density(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Constant(Density):
    TYPE: ClassVar[str] = "constant"
    value: float | int


@offbeat_define
class MolybdenumConstant(Density):
    TYPE: ClassVar[str] = "MolybdenumConstant"


@offbeat_define
class UO2Constant(Density):
    TYPE: ClassVar[str] = "UO2Constant"    
    # Optional overrides – None means “use base value in material dict”
    densityFraction: float | int | None = None
    theoreticalDensity: float | int | None = None


@offbeat_define
class UPuO2Constant(Density):
    TYPE: ClassVar[str] = "UPuO2Constant"  
    # Optional overrides – None means “use base value in material dict”
    densityFraction: float | int | None = None
    theoreticalDensity: float | int | None = None


@offbeat_define
class ZircaloyIaea(Density):
    TYPE: ClassVar[str] = "ZircaloyIaea"
    par1: float | int = 6595.2
    par2: float | int = 0.1477
    par3: float | int = 6690.0
    par4: float | int = 0.1855


@offbeat_define
class Steel1515TiSchumann(Density):
    TYPE: ClassVar[str] = "Steel1515TiSchumann"
    par1: float | int = 7900.2