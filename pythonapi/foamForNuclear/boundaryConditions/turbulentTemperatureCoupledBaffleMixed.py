from foamForNuclear.boundaryConditions.temperatureCoupledBase import TemperatureCoupledBase
from foamForNuclear.checkvalue import check_type


class TurbulentTemperatureCoupledBaffleMixed(TemperatureCoupledBase):
    """
    Temperature condition of conjugate heat transfer between two regions
    (OpenFOAM `compressible::turbulentTemperatureCoupledBaffleMixed`):
    continuity of the temperature and of the heat flux across the interface.
    It is a mixed condition whose reference value is the temperature of the
    neighbouring cell across the interface, weighted by the conductances of
    the two sides. Applied on the matching patches of both regions, which
    must be mapped patches (e.g. `mappedWall`) sampling each other.

    Parameters
    ----------
    value : float | int
        Initial temperature on the patch [K].
    Tnbr : str
        Name of the temperature field of the neighbour region (default `T`).
    kappaMethod : str
        How the thermal conductivity of this side is obtained (default
        `fluidThermo`): `fluidThermo` for a fluid region, `solidThermo` for
        a solid region with a solidThermo model, `lookup` for a region that
        registers its conductivity as a field, named by `kappa` (e.g. `k` for
        an OFFBEAT region solved by `extendedThermoMechanics`).
    kappa : str
        Name of the conductivity field, with `kappaMethod="lookup"` (default
        `None`).
    thicknessLayers : list[float]
        Thicknesses of thin layers between the regions (e.g. an oxide) [m]
        (default `None`: no layers). Needs `kappaLayers`.
    kappaLayers : list[float]
        Thermal conductivities of the layers [W/m/K], one per layer of
        `thicknessLayers` (default `None`).

    Examples
    --------
    The two sides of a fluid / OFFBEAT-wall interface ::

        bc.TurbulentTemperatureCoupledBaffleMixed(value=600)        # fluid
        bc.TurbulentTemperatureCoupledBaffleMixed(
            value=600, kappaMethod="lookup", kappa="k")             # wall
    """
    def __init__(
            self,
            value: float | int,
            Tnbr: str = "T",
            kappaMethod: str = "fluidThermo",
            kappa: str = None,
            thicknessLayers: list[float] = None,
            kappaLayers: list[float] = None,
        ):
        super().__init__(
            type="compressible::turbulentTemperatureCoupledBaffleMixed",
            value=value,
            kappaMethod=kappaMethod,
            kappa=kappa,
        )

        self.Tnbr = Tnbr
        self.thicknessLayers = thicknessLayers
        self.kappaLayers = kappaLayers
        self.check()

    def check(self) -> None:
        """
        Stop on the inputs that OpenFOAM rejects or that are surely wrong: a
        lookup without the name of the conductivity field, and layers without
        one conductivity per thickness.
        """
        if (self.kappaMethod == "lookup" and self.kappa is None):
            raise ValueError(
                "turbulentTemperatureCoupledBaffleMixed: kappaMethod 'lookup' "
                "needs kappa, the name of the conductivity field (e.g. 'k' for "
                "an OFFBEAT region)")
        if ((self.thicknessLayers is None) != (self.kappaLayers is None)
                or (self.thicknessLayers is not None
                    and len(self.thicknessLayers) != len(self.kappaLayers))):
            raise ValueError(
                "turbulentTemperatureCoupledBaffleMixed: thicknessLayers and "
                "kappaLayers must be given together, one conductivity per layer")

    @property
    def Tnbr(self):
        return self._Tnbr

    @Tnbr.setter
    def Tnbr(self, Tnbr) -> None:
        check_type("Tnbr", Tnbr, str)
        self._Tnbr = Tnbr
        self.__setitem__('Tnbr', Tnbr)

    @property
    def thicknessLayers(self):
        return self._thicknessLayers

    @thicknessLayers.setter
    def thicknessLayers(self, thicknessLayers) -> None:
        self._thicknessLayers = self._layer_list("thicknessLayers", thicknessLayers)

    @property
    def kappaLayers(self):
        return self._kappaLayers

    @kappaLayers.setter
    def kappaLayers(self, kappaLayers) -> None:
        self._kappaLayers = self._layer_list("kappaLayers", kappaLayers)

    def _layer_list(self, name: str, values) -> list | None:
        check_type(name, values, (list, tuple), none_ok=True)
        if (values is None):
            self.pop(name, None)
            return None
        values = list(values)
        for v in values:
            if (isinstance(v, bool) or not isinstance(v, (int, float)) or v <= 0):
                raise ValueError(f"{name}: positive numbers expected, got {v!r}")
        # The shortest text that reads back as the same float: no digit lost
        self.__setitem__(name, "(" + " ".join(repr(float(v)) for v in values) + ")")
        return values
