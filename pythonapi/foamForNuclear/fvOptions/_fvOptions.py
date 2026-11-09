from foamForNuclear.checkvalue import CheckedList, check_type, check_value
from foamForNuclear.common import OpenFOAMDict, Vector, List
from foamForNuclear.openfoamFile import OpenFOAMFile


# The selection modes this class can write (cellSet and points need entries
# that it does not have)
_SELECTION_MODE_TYPES = {"all", "cellZone"}


class FvOption(OpenFOAMDict):
    """
    Base class of a finite-volume option (an entry of `system/<region>/fvOptions`):
    a source or a constraint that a solver adds to its equations.

    Parameters
    ----------
    name : str
        Name of the entry in the fvOptions dictionary.
    type : str
        OpenFOAM type of the option (e.g. `meanVelocityForce`).
    active : bool
        Switch of the option (default `True`).
    """

    def __init__(self, name: str, type: str, active: bool=True):
        super().__init__(name=name)
        check_type("name", name, str)
        check_type("type", type, str)
        self["type"] = type
        self.active = active

    @property
    def active(self):
        return self._active

    @active.setter
    def active(self, active) -> None:
        check_type("active", active, bool)
        self._active = active
        self["active"] = active


class MeanVelocityForce(FvOption):
    """
    `meanVelocityForce` option: a uniform momentum source along the mean
    flow, the pressure gradient that keeps the mean velocity at `Ubar`. It is
    adjusted at every pressure correction and drives periodic (cyclic) ducts.
    The solver prints it after each correction, as "pressure gradient = ...".
    In a solver of rho*U (e.g. ``onePhaseMHD``) it is in Pa/m.

    Parameters
    ----------
    Ubar : list[float] | Vector
        Mean velocity to keep [m/s], e.g. `[0, 0, 0.01]`.
    name : str
        Name of the entry (default `momentumSource`).
    fields : list[str]
        The velocity field, one name (default `["U"]`).
    selectionMode : str {"all", "cellZone"}
        Cells where the source acts (default `all`).
    cellZone : str
        Cell zone, with `selectionMode` `cellZone`.
    relaxation : float | int
        Relaxation of the pressure-gradient update (default `1`).
    active : bool
        Switch of the option (default `True`).

    Notes
    -----
    In OpenFOAM v2606 the option writes its gradient to
    `<time>/<region>/uniform/momentumSourceProperties` but reads it from
    `<time>/uniform/`: a restart starts from a zero gradient, which a
    relaxation of 1 restores at the first pressure correction.
    """

    def __init__(
            self,
            Ubar: list[float] | Vector,
            name: str="momentumSource",
            fields: list[str]=None,
            selectionMode: str="all",
            cellZone: str=None,
            relaxation: float | int=1,
            active: bool=True,
        ):
        super().__init__(name=name, type="meanVelocityForce", active=active)

        if (fields is None):
            fields = ["U"]
        check_type("fields", fields, (list, List))
        if (len(fields) != 1):
            raise ValueError(f"meanVelocityForce acts on one velocity field, got {fields}")
        check_type("selectionMode", selectionMode, str)
        check_value("selectionMode", selectionMode, _SELECTION_MODE_TYPES)
        check_type("cellZone", cellZone, str, none_ok=True)
        check_type("relaxation", relaxation, (float, int))
        if (selectionMode == "cellZone" and cellZone is None):
            raise ValueError("meanVelocityForce: selectionMode cellZone needs cellZone")

        if (isinstance(Ubar, Vector)):
            Ubar = [Ubar.x, Ubar.y, Ubar.z]
        check_type("Ubar", Ubar, (list, List, tuple))
        if (len(Ubar) != 3):
            raise ValueError(f"meanVelocityForce: Ubar must have 3 components, got {Ubar}")

        coeffs = OpenFOAMDict()
        coeffs["selectionMode"] = selectionMode
        if (cellZone is not None):
            coeffs["cellZone"] = cellZone
        coeffs["fields"] = List(fields)
        coeffs["Ubar"] = List(list(Ubar))
        coeffs["relaxation"] = relaxation
        self["meanVelocityForceCoeffs"] = coeffs


class FvOptions(OpenFOAMFile):
    """
    The `system/<region>/fvOptions` file of a region: a list of
    :class:`FvOption` entries. It is written only if it holds an option.

    Parameters
    ----------
    region : str
        Name of the region (set by the solver at export).
    options : list[FvOption]
        Options of the region.
    """

    def __init__(self, region: str="", options: list[FvOption]=None):
        super().__init__(name="fvOptions", folder="system", region=region)
        self.options = CheckedList(FvOption, "fvOptions", options)

    def append(self, option: FvOption) -> None:
        """Add an option."""
        self.options.append(option)

    def __len__(self):
        return len(self.options)

    def __iter__(self):
        return iter(self.options)

    @property
    def is_empty(self) -> bool:
        return len(self.options) == 0

    @OpenFOAMFile._write_to_file
    def export_to_openfoam(self):
        text = ""
        for option in self.options:
            text += f"{option!r}\n"
        return text
