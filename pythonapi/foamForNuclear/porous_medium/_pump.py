from attrs import field

from foamForNuclear.common import FoamForNuclearDict, Vector
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.timeProfile import TimeProfile
from ._phases import Structure


@ffn_define
class PumpProperties(FoamForNuclearDict):
    """
    Entries of the ``pump`` sub-dictionary of a zone of ``structureProperties``.

    Parameters
    ----------
    momentumSource : Vector
        Momentum source [N/m3] in global coordinates. It enters the momentum
        equation multiplied by the fluid fraction, so that it acts as a
        pressure gradient [Pa/m] in the fluid.
    momentumSourceTimeProfile : TimeProfile, optional
        Factor of ``momentumSource`` as a function of time (``table``) or from
        an FMU (``fmi``). Without it the factor is 1.
    """
    momentumSource: Vector
    momentumSourceTimeProfile: TimeProfile | None = None


@ffn_define
class Pump(Structure):
    """
    Zone of ``structureProperties`` with a momentum source (a pump), written
    as the sub-dictionary ``pump`` of the zone, where the code reads it.

    Parameters
    ----------
    zones : list[str]
        Zones of the momentum source.
    volumeFraction : float
        Volume fraction of structure.
    Dh : float
        Hydraulic diameter [m] (required by the code in every zone).
    momentumSource : Vector
        Momentum source [N/m3] in global coordinates (see
        :class:`PumpProperties`).
    momentumSourceTimeProfile : TimeProfile, optional
        Factor of the source as a function of time or from an FMU.

    Notes
    -----
    The ``pump`` sub-dictionary is built at construction from
    ``momentumSource`` and ``momentumSourceTimeProfile``; to change it later,
    set ``pump`` to a new :class:`PumpProperties`.
    """
    momentumSource: Vector | None = field(default=None, metadata={"ffn_internal": True})
    momentumSourceTimeProfile: TimeProfile | None = field(default=None, metadata={"ffn_internal": True})
    pump: PumpProperties | None = None

    def __attrs_post_init__(self):
        if (self.momentumSource is not None and self.pump is None):
            self.pump = PumpProperties(
                momentumSource=self.momentumSource,
                momentumSourceTimeProfile=self.momentumSourceTimeProfile
            )
        super().__attrs_post_init__()
