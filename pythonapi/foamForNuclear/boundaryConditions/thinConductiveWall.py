from foamForNuclear.boundaryConditions.boundaryCondition import Patch
from foamForNuclear.checkvalue import check_positive, check_type


def _check_number(name, value) -> None:
    """None, or a number >= 0 (not a bool)."""
    if value is None:
        return
    if isinstance(value, bool):
        raise TypeError(f"{name} must be a number, got {value!r}")
    check_type(name, value, (float, int))
    check_positive(name, value)


class _ThinWallPatch(Patch):
    """
    Common part of the thin-wall conditions of the electric potential: the
    wall conductance [S] is given either as `cwall` (sigma_w t_w) or as the
    wall conductivity `sigma_w` [S/m] and thickness `t` [m].
    """

    def __init__(
            self,
            type: str,
            value: float | int=0,
            cwall: float | int=None,
            sigma_w: float | int=None,
            t: float | int=None,
        ):
        super().__init__(type=type, value=value)

        self.cwall = cwall
        self.sigma_w = sigma_w
        self.t = t
        self.check()

    def check(self) -> None:
        """
        Stop unless the conductance is given in exactly one of the two forms.
        Called at construction and when the field is written.
        """
        if (self.cwall is None and (self.sigma_w is None or self.t is None)):
            raise ValueError(
                f"{self.type}: give the wall conductance cwall [S], or the wall "
                "conductivity sigma_w [S/m] and thickness t [m]")
        if (self.cwall is not None and (self.sigma_w is not None or self.t is not None)):
            raise ValueError(
                f"{self.type}: give either cwall, or sigma_w and t, not both")

    @property
    def cwall(self):
        return self._cwall

    @cwall.setter
    def cwall(self, cwall) -> None:
        _check_number("cwall", cwall)
        self._cwall = cwall
        if (cwall is not None):
            # Read as a scalar field by the condition: "uniform" is mandatory
            self.__setitem__('cwall', f"uniform {cwall}")
        else:
            self.pop('cwall', None)

    @property
    def sigma_w(self):
        return self._sigma_w

    @sigma_w.setter
    def sigma_w(self, sigma_w) -> None:
        _check_number("sigma_w", sigma_w)
        self._sigma_w = sigma_w
        if (sigma_w is not None):
            self.__setitem__('sigma_w', sigma_w)
        else:
            self.pop('sigma_w', None)

    @property
    def t(self):
        return self._t

    @t.setter
    def t(self, t) -> None:
        _check_number("t", t)
        self._t = t
        if (t is not None):
            self.__setitem__('t', t)
        else:
            self.pop('t', None)


class ThinConductiveWall(_ThinWallPatch):
    """
    Electric-potential condition (field `Pot` of a ``onePhaseMHD`` region)
    for a thin wall of finite electrical conductivity with an insulating
    exterior, without meshing the wall. The current that enters the wall
    flows along it: j_n = -Sigma_w lap_t(Pot), with Sigma_w = sigma_w t_w the
    wall conductance [S]. `cwall` 0 gives an insulating wall.

    Options
    -------
    value : float | int
        Initial potential on the patch [V] (default `0`).
    cwall : float | int
        Wall conductance sigma_w t_w [S], written as `cwall uniform <value>`.
        For a conductance ratio c = sigma_w t_w/(sigma_f L), cwall = c sigma_f L.
        Give `cwall`, or `sigma_w` and `t`.
    sigma_w : float | int
        Electrical conductivity of the wall [S/m] (with `t`).
    t : float | int
        Thickness of the wall [m] (with `sigma_w`).

    Notes
    -----
    A cell with current-carrying thin-wall conditions on two faces (a
    corner) stops ``onePhaseMHD`` unless `allowThinWallCorners` is set in
    :class:`foamForNuclear.solvers.mhd.MHDOptions`.
    """

    def __init__(
            self,
            value: float | int=0,
            cwall: float | int=None,
            sigma_w: float | int=None,
            t: float | int=None,
        ):
        super().__init__(
            type="thinConductiveWall", value=value, cwall=cwall,
            sigma_w=sigma_w, t=t)
