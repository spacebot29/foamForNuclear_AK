from foamForNuclear.boundaryConditions.boundaryCondition import Patch
from foamForNuclear.checkvalue import check_type


class HydrogenTransport(Patch):
    """
    Boundary condition for the dissolved hydrogen concentration `Css`. It
    balances the diffusive flux from the cell next to the patch, the flux of
    the transport solver (`phiH`) and an imposed ingress flux. With
    `ingressRate = 0` the net hydrogen flux through the patch is zero.

    Use `zeroGradient` for the `Ctot` and `Cpp` fields.

    Options
    -------
    ingressRate : scalar
        Hydrogen ingress flux into the cladding (wt.ppm m/s, positive inwards).
        (default: 0; required: False)

    value : scalar
        Initial patch value. If missing, the values of the cells next to the
        patch are used.
        (required: False)
    """

    def __init__(self, ingressRate: float | int = 0, value: float | int = None):
        super().__init__(type="hydrogenTransport", value=value)
        self.ingressRate = ingressRate

    @property
    def ingressRate(self):
        return self._ingressRate

    @ingressRate.setter
    def ingressRate(self, ingressRate) -> None:
        check_type("ingressRate", ingressRate, (int, float))
        self._ingressRate = ingressRate
        self.__setitem__("ingressRate", f"uniform {ingressRate}")
