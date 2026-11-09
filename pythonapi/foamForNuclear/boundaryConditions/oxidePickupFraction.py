from foamForNuclear.boundaryConditions.hydrogenTransport import HydrogenTransport
from foamForNuclear.checkvalue import check_type


class OxidePickupFraction(HydrogenTransport):
    """
    `hydrogenTransport` boundary condition whose ingress flux comes from the
    waterside corrosion of the patch: a fraction `pickupFraction` of the
    hydrogen released by the oxidation enters the cladding. Needs a corrosion
    model on the patch (field `oxideThickness`).

    Options
    -------
    value : scalar
        Initial patch value.
        (required: False)

    pickupFraction : scalar
        Hydrogen pick-up fraction. Typical values: Zircaloy-4 0.15-0.2,
        ZIRLO 0.25, M5 0.15.
        (default: 0.15; required: False)
    """

    def __init__(
        self,
        value: float | int = None,
        pickupFraction: float | int = 0.15,
    ):
        super().__init__(value=value)
        self.type = "oxidePickupFraction"
        self.pickupFraction = pickupFraction

    @property
    def pickupFraction(self):
        return self._pickupFraction

    @pickupFraction.setter
    def pickupFraction(self, pickupFraction) -> None:
        check_type("pickupFraction", pickupFraction, (int, float))
        self._pickupFraction = pickupFraction
        self.__setitem__("pickupFraction", pickupFraction)
