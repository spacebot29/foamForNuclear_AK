from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class PoissonRatio(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Constant(PoissonRatio):
    TYPE: ClassVar[str] = "constant"
    value: float | int


@offbeat_define
class MolybdenumConstant(PoissonRatio):
    TYPE: ClassVar[str] = "MolybdenumConstant"


@offbeat_define
class UO2Constant(PoissonRatio):
    TYPE: ClassVar[str] = "UO2Constant"


@offbeat_define
class UPuO2Constant(PoissonRatio):
    TYPE: ClassVar[str] = "UPuO2Constant"


@offbeat_define
class ZircaloyConstant(PoissonRatio):
    TYPE: ClassVar[str] = "ZircaloyConstant"


@offbeat_define
class ZircaloyMatpro(PoissonRatio):
    TYPE: ClassVar[str] = "ZircaloyMatpro"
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
class Steel1515TiTobbe(PoissonRatio):
    TYPE: ClassVar[str] = "Steel1515TiTobbe"
    par1: float | int = 0.277
    par2: float | int = 6e-5