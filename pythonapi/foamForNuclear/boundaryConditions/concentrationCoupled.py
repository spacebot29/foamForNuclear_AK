from foamForNuclear.checkvalue import check_type, check_value
from .boundaryCondition import Patch


_REGION_COUPLED_TYPES = {"regionCoupledOFFBEAT"}


class ConcentrationCoupled(Patch):
    """
    Coupled concentration boundary condition for a pair of
    `regionCoupledOFFBEAT` patches coupled via AMI, e.g. the fission product
    concentrations `N_<species>` across the buffer-IPyC gap of a TRISO particle.

    The diffusive flux D dC/dn is the same on both sides. Without a transfer
    coefficient the concentration is continuous across the interface; with a
    transfer coefficient h the flux is h times the concentration jump. The owner
    patch holds the coefficient of the pair. Both patches must use this condition.

    Options
    -------
    value : scalar
        Initial concentration on the patch.
        (required: True)

    patchType : word
        Type of the underlying fvPatch. Must be set to `regionCoupledOFFBEAT`.
        (default: regionCoupledOFFBEAT; required: False)

    diffusivity : word
        Name of the diffusivity field. None: "diff" + field name (e.g. diffN_Cs).
        (default: None; required: False)

    transferCoefficient : scalar
        Transfer coefficient across the interface (m/s), must be positive.
        If not given: no resistance (continuous concentration).
        (default: None; required: False)
    """

    def __init__(
            self,
            value: float,
            patchType: str="regionCoupledOFFBEAT",
            diffusivity: str | None=None,
            transferCoefficient: float | int | None=None
        ):
        super().__init__(type="concentrationCoupled", value=value)

        self.patchType = patchType
        self.diffusivity = diffusivity
        self.transferCoefficient = transferCoefficient


    @property
    def patchType(self):
        return self._patchType

    @patchType.setter
    def patchType(self, patchType) -> None:
        check_type("patchType", patchType, str)
        check_value("patchType", patchType, _REGION_COUPLED_TYPES)
        self._patchType = patchType
        self.__setitem__('patchType', patchType)


    @property
    def diffusivity(self):
        return self._diffusivity

    @diffusivity.setter
    def diffusivity(self, diffusivity) -> None:
        check_type("diffusivity", diffusivity, str, none_ok=True)
        self._diffusivity = diffusivity
        if diffusivity is not None:
            self.__setitem__('diffusivity', diffusivity)


    @property
    def transferCoefficient(self):
        return self._transferCoefficient

    @transferCoefficient.setter
    def transferCoefficient(self, transferCoefficient) -> None:
        check_type("transferCoefficient", transferCoefficient, (float, int), none_ok=True)
        if transferCoefficient is not None and transferCoefficient <= 0:
            raise ValueError("transferCoefficient must be > 0 (omit it for no resistance)")
        self._transferCoefficient = transferCoefficient
        if transferCoefficient is not None:
            self.__setitem__('transferCoefficient', transferCoefficient)
