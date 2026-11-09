from foamForNuclear.checkvalue import check_type
from .fuelRodGap import FuelRodGap


class TrisoGap(FuelRodGap):
    """
    Coupled boundary condition for the **spherical gap** between two TRISO
    layers (usually buffer and IPyC). The total gap conductance is
    :math:`h = h_{gas} + h_{rad} + h_{contact}`, with the gas term written for
    a spherical shell and the gas properties taken from the gap gas model
    (usually `gap_gas.TRISO`).

    This boundary condition must be applied symmetrically on a *pair* of
    `regionCoupledOFFBEAT` patches (see `mesh.sphere_1d(gaps=...)`).

    Options
    -------
    Same as `FuelRodGap`, plus:

    jumpDistance : scalar or None
        Temperature jump distance (m) of this surface. If given, it must be
        given on both patches. If None, it is computed from the gas
        properties and pressure (FRAPCON).
        (default: None; required: False)

    relaxGapWidth : scalar
        Relaxation factor for the gap width update.
        (default: 1; required: False)
    """

    def __init__(
            self,
            value: float,
            roughness: float,
            jumpDistance: float | None=None,
            coupled: bool=True,
            patchType: str="regionCoupledOFFBEAT",
            kappa: str="k",
            emissivity: str="emissivity",
            gapGasModel: str="gapGas",
            relax: float=1,
            relaxGapWidth: float=1
        ):
        super().__init__(
            value=value,
            roughness=roughness,
            coupled=coupled,
            patchType=patchType,
            kappa=kappa,
            emissivity=emissivity,
            gapGasModel=gapGasModel,
            relax=relax,
        )
        self.type = "trisoGap"
        self.jumpDistance = jumpDistance
        self.relaxGapWidth = relaxGapWidth


    @property
    def jumpDistance(self):
        return self._jumpDistance

    @jumpDistance.setter
    def jumpDistance(self, jumpDistance) -> None:
        check_type("jumpDistance", jumpDistance, (int, float), none_ok=True)
        self._jumpDistance = jumpDistance
        if (jumpDistance is not None):
            self.__setitem__('jumpDistance', f"uniform {jumpDistance}")


    @property
    def relaxGapWidth(self):
        return self._relaxGapWidth

    @relaxGapWidth.setter
    def relaxGapWidth(self, relaxGapWidth) -> None:
        check_type("relaxGapWidth", relaxGapWidth, (int, float))
        self._relaxGapWidth = relaxGapWidth
        self.__setitem__('relaxGapWidth', relaxGapWidth)
