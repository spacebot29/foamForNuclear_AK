from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class YoungModulus(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Constant(YoungModulus):
    TYPE: ClassVar[str] = "constant"
    value: float | int


@offbeat_define
class SteelD9Hofman(YoungModulus):
    TYPE: ClassVar[str] = "SteelD9Hofman"
    par1: float | int = 2.01e5
    par2: float | int = 79.29


@offbeat_define
class UO2Matpro(YoungModulus):
    TYPE: ClassVar[str] = "UO2Matpro"
    # Optional override – None means “use baseProperties / C++ default”
    densityFraction: float | int | None = None
    par1: float | int = 2.334e11
    par2: float | int = 2.752
    par3: float | int = 1.0915e-4


@offbeat_define
class UPuO2Matpro(YoungModulus):
    TYPE: ClassVar[str] = "UPuO2Matpro"
    # Optional override – None means “use baseProperties / C++ default”
    densityFraction: float | int | None = None
    oxygenMetalRatio: float | int | None = None
    #
    par1: float | int = 2.334e11
    par2: float | int = 2.752
    par3: float | int = 1.0915e-4


@offbeat_define
class ZircaloyMatproMatpro(YoungModulus):
    TYPE: ClassVar[str] = "ZircaloyMatpro"
    fastFluenceName: str = "fastFluence"
    coldWork: float | int = 0.0
    oxyCon: float | int = 0.0
    par1: float | int = 6.61e11
    par2: float | int = 5.912e8
    par3: float | int = 2.6e10
    par4: float | int = 0.88
    par5: float | int = 0.12
    par6: float | int = 1e25
    par7: float | int = 1.088e11
    par8: float | int = 5.475e7
    par9: float | int = 9.21e10
    par10: float | int = 4.05e7


@offbeat_define
class Molybdenum(YoungModulus):
    TYPE: ClassVar[str] = "Molybdenum"
    par1: float | int = 3.349E+11
    par2: float | int = 5.101E+07


@offbeat_define
class BufferParfume(YoungModulus):
    TYPE: ClassVar[str] = "BufferParfume"
    fastFluenceName: str = "fastFluence"
    densityName: str = "rho"
    par1: float | int = 25.5
    par2: float | int = 0.384
    par3: float | int = 0.324e-3
    par4: float | int = 0.23
    par5: float | int = 1.5e-4
    par6: float | int = 20.0


@offbeat_define
class PyCParfume(YoungModulus):
    TYPE: ClassVar[str] = "PyCParfume"
    fastFluenceName: str = "fastFluence"
    densityName: str = "rho"
    asFabricatedAnisotropy: float | int = 1.0
    crystalliteDiameter: float | int = 30.0
    par1: float | int = 25.5
    par2: float | int = 0.384
    par3: float | int = 0.324e-3
    par4: float | int = 1.463
    par5: float | int = -0.463
    par6: float | int = 2.985
    par7: float | int = -0.0662
    par8: float | int = 0.23
    par9: float | int = 0.00015
    par10: float | int = 20.0
    par11: float | int = 0.481
    par12: float | int = 0.519


@offbeat_define
class SiCParfume(YoungModulus):
    TYPE: ClassVar[str] = "SiCParfume"
    temp1: float | int = 25.0
    temp2: float | int = 940.0
    temp3: float | int = 1215.0
    temp4: float | int = 1600.0
    E1: float | int = 428.0
    E2: float | int = 375.0
    E3: float | int = 340.0
    E4: float | int = 198.0


@offbeat_define
class UPuO2SckCen(YoungModulus):
    TYPE: ClassVar[str] = "UPuO2SckCen"
    # Optional override – None means “use baseProperties / C++ default”
    oxygenMetalRatio: float | int | None = None
    #
    E1: float | int = 428.0
    E2: float | int = 375.0
    E3: float | int = 340.0
    EUO2: float | int = 218.74
    EPuO2: float | int = 249.45


@offbeat_define
class SiCSnead(YoungModulus):
    TYPE: ClassVar[str] = "SiCSnead"
    porosity: float | int = 0.0
    E0: float | int = 460e9
    T0: float | int = 962.0
    B: float | int = 0.04e9
    C: float | int = 0.0


@offbeat_define
class Steel1515TiTobbe(YoungModulus):
    TYPE: ClassVar[str] = "Steel1515TiTobbe"
    par1: float | int = 202.7
    par2: float | int = 81.67e-3


@offbeat_define
class WatrousHastelloyN(YoungModulus):
    TYPE: ClassVar[str] = "WatrousHastelloyN"
    par1: float | int = 9.944e-08
    par2: float | int = 1.178e-4
    par3: float | int = 1.033e-1
    par4: float | int = 220.9