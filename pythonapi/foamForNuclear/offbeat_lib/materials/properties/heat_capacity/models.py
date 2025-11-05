from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class HeatCapacity(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Constant(HeatCapacity):
    TYPE: ClassVar[str] = "constant"
    value: float | int


@offbeat_define
class Steel1515TiBanerjee(HeatCapacity):
    TYPE: ClassVar[str] = "Steel1515TiBanerjee"
    par1: float | int = 431
    par2: float | int = 0.177
    par3: float | int = 8.72e-5


@offbeat_define
class UPuO2Fink(HeatCapacity):
    TYPE: ClassVar[str] = "UPuO2Fink"
    C1: float | int = 322.49
    C2: float | int = 1.4679e-2
    C3: float | int = 0
    theta: float | int = 587.41
    Ea: float | int = 18531.7


@offbeat_define
class ZircaloyIaea(HeatCapacity):
    TYPE: ClassVar[str] = "ZircaloyIaea"
    par1: float | int = 255.66
    par2: float | int = 0.1024
    par3: float | int = 597.1
    par4: float | int = 0.4088
    par5: float | int = 1.565E-4
    par6: float | int = 1058.4
    par7: float | int = 1213.8
    par8: float | int = 2.0
    par9: float | int = 719.61


@offbeat_define
class UO2Matpro(HeatCapacity):
    TYPE: ClassVar[str] = "UO2Matpro"
    OM: float | int = 2.0
    K1: float | int = 296.7
    K2: float | int = 2.43e-2
    K3: float | int = 8.745e7
    phi: float | int = 535.285
    ED: float | int = 1.577e5
    par1: float | int = 2.0
    par2: float | int = 2.0
    par3: float | int = 2.0


@offbeat_define
class UPuO2Matpro(HeatCapacity):
    TYPE: ClassVar[str] = "UPuO2Matpro"
    OM: float | int = 2.0
    K1: float | int = 347.4
    K2: float | int = 3.95e4
    K3: float | int = 3.86e7
    theta: float | int = 571
    ED: float | int = 1.967e5


@offbeat_define
class ZircaloyMatpro(HeatCapacity):
    TYPE: ClassVar[str] = "ZircaloyMatpro"


@offbeat_define
class Molybdenum(HeatCapacity):
    TYPE: ClassVar[str] = "Molybdenum"
    par1: float | int = 9.74E-06
    par2: float | int = 5.37E-2
    par3: float | int = 235


@offbeat_define
class SiCSnead(HeatCapacity):
    TYPE: ClassVar[str] = "SiCSnead"
    par1: float | int = 925.65
    par2: float | int = 0.3772
    par3: float | int = -7.9259e-5
    par3: float | int = -3.19446e7