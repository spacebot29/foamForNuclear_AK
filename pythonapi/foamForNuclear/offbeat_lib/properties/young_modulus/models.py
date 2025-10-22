from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class YoungModulus(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Constant(YoungModulus):
    TYPE: ClassVar[str] = "constant"
    E: float | int


@offbeat_define
class D9Hofman(YoungModulus):
    TYPE: ClassVar[str] = "D9Hofman"
    par1: float | int = 2.01e5
    par2: float | int = 79.29


@offbeat_define
class UO2MATPRO(YoungModulus):
    TYPE: ClassVar[str] = "UO2MATPRO"
    densityFraction: float | int = 0.95
    par1: float | int = 2.334e11
    par2: float | int = 2.752
    par3: float | int = 1.0915e-4


@offbeat_define
class UPuO2MATPRO(YoungModulus):
    TYPE: ClassVar[str] = "UPuO2MATPRO"
    densityFraction: float | int = 0.95
    oxygenMetalRatio: float | int
    par1: float | int = 2.334e11
    par2: float | int = 2.752
    par3: float | int = 1.0915e-4


@offbeat_define
class ZyMATPROMATPRO(YoungModulus):
    TYPE: ClassVar[str] = "ZyMATPRO"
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
class Mo(YoungModulus):
    TYPE: ClassVar[str] = "Mo"
    par1: float | int = 3.349E+11
    par2: float | int = 5.101E+07


@offbeat_define
class BufferPARFUME(YoungModulus):
    TYPE: ClassVar[str] = "BufferPARFUME"
    fastFluenceName: str = "fastFluence"
    densityName: str = "rho"
    par1: float | int = 25.5
    par2: float | int = 0.384
    par3: float | int = 0.324e-3
    par4: float | int = 0.23
    par5: float | int = 1.5e-4
    par6: float | int = 20.0


@offbeat_define
class PyCPARFUME(YoungModulus):
    TYPE: ClassVar[str] = "PyCPARFUME"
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
class SiCPARFUME(YoungModulus):
    TYPE: ClassVar[str] = "SiCPARFUME"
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
    oxygenMetalRatio: float | int = 2.0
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
    TYPE: ClassVar[str] = "steel1515TiTobbe"
    par1: float | int = 202.7
    par2: float | int = 81.67e-3


@offbeat_define
class WatrousHastelloyN(YoungModulus):
    TYPE: ClassVar[str] = "WatrousHastelloyN"
    par1: float | int = 9.944e-08
    par2: float | int = 1.178e-4
    par3: float | int = 1.033e-1
    par4: float | int = 220.9





@offbeat_define
class MoConstant(YoungModulus):
    TYPE: ClassVar[str] = "MoConstant"


@offbeat_define
class UO2Constant(YoungModulus):
    TYPE: ClassVar[str] = "UO2Constant"


@offbeat_define
class UPuO2Constant(YoungModulus):
    TYPE: ClassVar[str] = "UPuO2Constant"


@offbeat_define
class ZyConstant(YoungModulus):
    TYPE: ClassVar[str] = "ZyConstant"


@offbeat_define
class ZyMATPRO(YoungModulus):
    TYPE: ClassVar[str] = "ZyMATPRO"
    fastFluenceName: str = "fastFluence"
    YoungModulusName: str = "E"
    coldWork: float | int = 0.0
    oxyCon: float | int = 0.0
    par1: float | int = 7.07e11
    par2: float | int = 2.315e8
    par3: float | int = 2.6e10
    par4: float | int = 0.88
    par5: float | int = 0.12
    par6: float | int = 1e25
    par7: float | int = 4.04e10
    par8: float | int = 2.168e7
    par9: float | int = 3.49e10
    par10: float | int = 1.66e7


@offbeat_define
class Steel1515TiTobbe(YoungModulus):
    TYPE: ClassVar[str] = "steel1515TiTobbe"
    par1: float | int = 0.277
    par2: float | int = 6e-5