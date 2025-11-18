from foamForNuclear.offbeat_lib import OffbeatDict
from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar


@offbeat_define
class Conductivity(OffbeatDict):
    TYPE: ClassVar[str] = "none"


@offbeat_define
class Constant(Conductivity):
    TYPE: ClassVar[str] = "constant"
    value: float | int


@offbeat_define
class UO2Matpro(Conductivity):
    TYPE: ClassVar[str] = "UO2Matpro"
    # Optional overrides – None means “use baseProperties / C++ default”
    GdContent: float | int | None = None
    densityFraction: float | int | None = None
    #
    burnupName: str = "Bu"
    par1: float | int = 0.0452
    par2: float | int = 0.000246
    par3: float | int = 0.00187
    par4: float | int = 1.1599
    par5: float | int = 0.9
    par6: float | int = 0.04
    par7: float | int = 0.038
    par8: float | int = 0.28
    par9: float | int = 396.0
    par10: float | int = 6380.0
    par11: float | int = 3.5e9
    par12: float | int = 2.0 
    par13: float | int = 16360.0


@offbeat_define
class Molybdenum(Conductivity):
    TYPE: ClassVar[str] = "Molybdenum"
    par1: float | int = 9.128E-06
    par2: float | int = 4.945E-2
    par3: float | int = 152


@offbeat_define
class UO2Nfir(Conductivity):
    TYPE: ClassVar[str] = "UO2Nfir"
    # Optional overrides – None means “use baseProperties / C++ default”
    GdContent: float | int | None = None
    densityFraction: float | int | None = None
    #
    burnupName: str = "Bu"


@offbeat_define
class BufferParfume(Conductivity):
    TYPE: ClassVar[str] = "BufferParfume"
    densityName: str = "rho"
    initialDensity: float | int = 1000.0
    # Optional override – None means “use baseProperties / C++ default”
    theoreticalDensity: float | int | None = None
    initialConductivity: float | int = 0.5
    theoreticalConductivity: float | int = 4.0


@offbeat_define
class SiCParfume(Conductivity):
    TYPE: ClassVar[str] = "SiCParfume"
    par1: float | int = 17885.0
    par2: float | int = 2.0


@offbeat_define
class ZircaloyRelap(Conductivity):
    TYPE: ClassVar[str] = "ZircaloyRelap"
    par1: float | int = 7.51
    par2: float | int = 2.09e-2
    par3: float | int = 1.45e-5
    par4: float | int = 7.67e-9


@offbeat_define
class HastelloyNSwindeman(Conductivity):
    TYPE: ClassVar[str] = "HastelloyNSwindeman"
    par1: float | int = 8.431
    par2: float | int = 0.0205


@offbeat_define
class Steel1515TiTobbe(Conductivity):
    TYPE: ClassVar[str] = "Steel1515TiTobbe"
    par1: float | int = 13.95
    par2: float | int = 1.163e-2


@offbeat_define
class UO2Ifa601(Conductivity):
    TYPE: ClassVar[str] = "UO2Ifa601"
    burnupName: str = "Bu"
    par1: float | int = 40
    par2: float | int = 5
    par3: float | int = 0.24
    par4: float | int = 0.457
    par5: float | int = 0.00433
    par6: float | int = 0.11
    par7: float | int = 0.0000132
    par8: float | int = 0.00188


@offbeat_define
class UPuO2Brancheria(Conductivity):
    TYPE: ClassVar[str] = "UPuO2Brancheria"
    # Optional override – None means “use baseProperties / C++ default”
    densityFraction: float | int | None = None


@offbeat_define
class UPuO2Kato(Conductivity):
    TYPE: ClassVar[str] = "UPuO2Kato"
    # Optional override – None means “use baseProperties / C++ default”
    densityFraction: float | int | None = None


@offbeat_define
class UPuO2LanningBeyer(Conductivity):
    TYPE: ClassVar[str] = "UPuO2LanningBeyer"
    # Optional override – None means “use baseProperties / C++ default”
    densityFraction: float | int | None = None
    burnupName: str = "Bu"


@offbeat_define
class MaUPuO2Magni(Conductivity):
    TYPE: ClassVar[str] = "MaUPuO2Magni"
    burnupName: str = "Bu"
    kappaInf: float | int = 1.755
    phi: float | int = 128.75e3
    A0: float | int = 0.01926
    Ax: float | int = 1.06e-6
    APu: float | int = 2.63e-8
    B0: float | int = 2.39e-4
    BPu: float | int = 1.37e-13
    D: float | int = 5.27e9
    E: float | int = 17109.5


@offbeat_define
class UPuO2Philipponeau(Conductivity):
    TYPE: ClassVar[str] = "UPuO2Philipponeau"
    burnupName: str = "Bu"
    B: float | int = 2.885e-4
    C: float | int = 76.38e-12