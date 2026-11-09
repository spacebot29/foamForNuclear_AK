from foamForNuclear.boundaryConditions.thinConductiveWall import _ThinWallPatch


class IntegralHartmann(_ThinWallPatch):
    """
    Electric-potential condition (field `Pot` of a ``onePhaseMHD`` region)
    for a Hartmann wall (normal, or nearly normal, to B0) whose Hartmann layer
    is not resolved by the mesh: the thin-wall condition of
    :class:`ThinConductiveWall` with the conductance of the wall plus that of
    the Hartmann layer, Sigma_eff = sigma_w t_w + sigma_f delta_H. `cwall` 0
    gives an insulating wall, with the current of the Hartmann layer still
    modelled.

    Options
    -------
    value : float | int
        Initial potential on the patch [V] (default `0`).
    cwall : float | int
        Wall conductance sigma_w t_w [S], written as `cwall uniform <value>`.
        Give `cwall`, or `sigma_w` and `t`.
    sigma_w : float | int
        Electrical conductivity of the wall [S/m] (with `t`).
    t : float | int
        Thickness of the wall [m] (with `sigma_w`).

    Notes
    -----
    Use only on walls normal or nearly normal to B0, with a slip velocity
    condition on the same patch.
    """

    def __init__(
            self,
            value: float | int=0,
            cwall: float | int=None,
            sigma_w: float | int=None,
            t: float | int=None,
        ):
        super().__init__(
            type="integralHartmann", value=value, cwall=cwall,
            sigma_w=sigma_w, t=t)
