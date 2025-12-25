from __future__ import annotations

from foamForNuclear._attrs_tools import offbeat_define
from typing import ClassVar
from foamForNuclear.common import OffbeatDict
from attrs import field

@offbeat_define
class FissionGasRelease(OffbeatDict):
    TYPE: ClassVar[str] = "none"


# A helper class to define Sciantix input settings
# Default corresponds to classic LWR settings
@offbeat_define
class SciantixDict(OffbeatDict):
        iverification: int                                   = 0 #(0= no verification)
        igrain_growth: int                                   = 1 #(1 = ainscough)
        iinert_gas_behavior: int                             = 1 #(1= do IGB)
        igas_diffusion_coefficient: int                      = 1 #(1= Turnbull et al., 1988)
        iintra_bubble_evolution: int                         = 1 #(1=Pizzocri et al., 2018)
        ibubble_radius: int                                  = 1 #(1= Olander&Wongy, 2006)
        iresolution_rate: int                                = 1 #(1=Turnbull 1971)
        itrapping_rate: int                                  = 1 #(1= Ham 1958)
        inucleation_rate: int                                = 1 #(1= Baker 1971)
        isolver: int                                         = 1 #(1= SDA, Pizzocri et al., 2019)
        iformat_output: int                                  = 1 #(1 = output.txt, values separated by tabs)
        igrain_boundary_vacancy_diffusion_coefficient: int   = 1 #(1= Reynolds and Burton, 1979)
        igrain_boundary_behaviour: int                       = 1 #(1= do InterGranularGasBehavior - Pastore et al., 2013; Barani et al., 2017)
        igrain_boundary_micro_cracking: int                  = 1 #(1 = Barani et al., 2017)
        igrain_recrystallization: int                        = 0 #(0 = non active)
        ifuel_reactor_type: int                              = 0 #(0=UO2/PWR)
        igas_effective_coefficient: int                      = 1 #gas effective (=0) or single atom (=1)
        igas_sweeping: int                                   = 1 #add boundary gas sweeping
        imicro_cracking_span: int                            = 0    
        sf_resolution_rate: int                              = 1
        sf_trapping_rate: int                                = 1
        sf_nucleation_rate: int                              = 1
        sf_diffusion_rate: int                               = 1

@offbeat_define
class Sciantix(FissionGasRelease):
    TYPE: ClassVar[str] = "SCIANTIX"
    nFrequency: int = 1
    relax: float | int = 1.0
    addToRegistry: bool = False
    refabricatedRod: bool = False
    SCIANTIX: SciantixDict = field(factory=SciantixDict)