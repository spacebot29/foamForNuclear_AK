from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class ThermalExpansion(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Constant(ThermalExpansion):
    TYPE: ClassVar[str] = "constant"
    alpha: float | int
    Tref: float | int


@offbeat_define
class Steel1515TiGehr(ThermalExpansion):
    TYPE: ClassVar[str] = "steel1515TiGehr"
    par1: float | int = -3.101e-4
    par2: float | int = 1.545e-5
    par3: float | int = 2.75e-9


@offbeat_define
class UPuO2Lemehov(ThermalExpansion):
    TYPE: ClassVar[str] = "UPuO2Lemehov"
    b0: float | int = -0.3080
    b1: float | int =  3.4303
    b2: float | int = -1.9157
    b3: float | int =  3.4636
    by: float | int =  3.98


@offbeat_define
class MAMOXKato(ThermalExpansion):
    TYPE: ClassVar[str] = "MAMOXKato"
    ratioPuMetal: float | int
    oxygenMetalRatio: float | int =  2.0


@offbeat_define
class UPuO2Martin(ThermalExpansion):
    TYPE: ClassVar[str] = "UPuO2Martin"
    oxygenMetalRatio: float | int =  2.0
    par1: float | int = 9.828e-6
    par2: float | int = -6.39e-10
    par3: float | int = 1.33e-12
    par4: float | int = -1.757e-17
    par5: float | int = 1.1833e-5
    par6: float | int = -5.013e-9
    par7: float | int = 3.756e-12
    par8: float | int = -6.125e-17


@offbeat_define
class UPuO2MATPRO(ThermalExpansion):
    TYPE: ClassVar[str] = "UPuO2MATPRO"
    par1: float | int = -3.9735e-4
    par2: float | int = 8.4955e-6
    par3: float | int = 2.15130e-9
    par4: float | int = 3.7143e-16
    par5: float | int = -4.972e-4
    par6: float | int =  7.107e-6
    par7: float | int =  2.581e-9
    par8: float | int =  1.140e-13


@offbeat_define
class ZyMATPRO(ThermalExpansion):
    TYPE: ClassVar[str] = "ZyMATPRO"
    par1: float | int = 4.441e-6
    par2: float | int = 1.238e-3
    par3: float | int = 6.721e-6
    par4: float | int = 2.073e-3
    par5: float | int = 9.7e-6
    par6: float | int = 1.10e-2
    par7: float | int = 9.45e-3


@offbeat_define
class Mo(ThermalExpansion):
    TYPE: ClassVar[str] = "Mo"
    par1: float | int = 4.985E-06
    par2: float | int = 6.667E-10


@offbeat_define
class BufferPARFUME(ThermalExpansion):
    TYPE: ClassVar[str] = "BufferPARFUME"
    par1: float | int = 5.0
    par2: float | int = 0.11
    par3: float | int = 400.0
    par4: float | int = 700.0


@offbeat_define
class PyCPARFUME(ThermalExpansion):
    TYPE: ClassVar[str] = "PyCPARFUME"
    asFabricatedAnisotropy: float | int = 1.0
    sphereCoordinate: bool = True
    par1: float | int = 30.0
    par2: float | int = 37.5
    par3: float | int = 0.11
    par4: float | int = 673.0
    par5: float | int = 700.0
    par6: float | int = 36.0


@offbeat_define
class PyCPARFUME(ThermalExpansion):
    TYPE: ClassVar[str] = "PyCPARFUME"
    asFabricatedAnisotropy: float | int = 1.0
    sphereCoordinate: bool = True
    par1: float | int = 30.0
    par2: float | int = 37.5
    par3: float | int = 0.11
    par4: float | int = 673.0
    par5: float | int = 700.0
    par6: float | int = 36.0


@offbeat_define
class SiCPARFUME(ThermalExpansion):
    TYPE: ClassVar[str] = "SiCPARFUME"
    thermalExpansionCoefficient: float | int = 4.9e-6


@offbeat_define
class UO2RELAP(ThermalExpansion):
    TYPE: ClassVar[str] = "UO2RELAP"
    K1: float | int = 9.8e-6
    K2: float | int = 2.61e-3
    K3: float | int = 3.16e-1
    ED: float | int = 1.32e-19
    k: float | int = 1.38e-23


@offbeat_define
class SiCSnead(ThermalExpansion):
    TYPE: ClassVar[str] = "SiCSnead"
    par1: float | int = -1.8276
    par2: float | int = 0.0178
    par3: float | int = -1.5544e-5
    par4: float | int = 4.5246e-9
    par5: float | int = 5e-6
    Treference: float | int = 298


@offbeat_define
class SwindemanHastelloyN(ThermalExpansion):
    TYPE: ClassVar[str] = "SwindemanHastelloyN"
    par1: float | int = 0.005291
    par2: float | int = 9.682
    par3: float | int = 107.8