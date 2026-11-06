from foamForNuclear.boundaryConditions.boundaryCondition import Patch
from foamForNuclear.checkvalue import check_positive, check_type, check_value


# The neighbour patch must coincide with this patch: the condition rejects
# the other sample modes and any offset
_COUPLED_SAMPLE_MODE_TYPES = {"nearestPatchFace", "nearestPatchFaceAMI"}

# Relaxation of the neighbour potential, and the entries that IQN-ILS reads
# (with relaxation none the condition ignores them, with a warning)
_RELAXATION_TYPES = {"none", "IQN-ILS"}
_RELAXATION_OPTIONS = (
    "initialRelaxation", "maxColumns", "filterTolerance", "reuseSteps", "freeLevel"
)


def _check_number(name, value, types) -> None:
    """None, or a number of `types`; a bool is refused (it is an int in Python,
    but the condition cannot read `true` as a number)."""
    if isinstance(value, bool):
        raise TypeError(f"{name} must be a number, got {value!r}")
    check_type(name, value, types, none_ok=True)


class ElectricallyCoupledMixed(Patch):
    """
    Electric-potential condition that couples two regions in electrical
    contact, e.g. a liquid metal (``onePhaseMHD``) and a conducting wall
    (``electricalConduction``): continuity of the potential and of the normal
    current density sigma dPot/dn. Applied on the matching patches of both
    regions.

    By default the neighbour is the one of the patch, which must then be a
    mapped patch (e.g. a `mappedWall` with `sampleRegion` and `samplePatch`).
    With `sampleRegion` and `samplePatch` (or `coupleGroup`) given here, the
    condition samples its own neighbour ("own sampling"): the patch needs not
    be mapped, or can be mapped to another region. A fluid wall can then be
    mapped to a thermal wall region for the temperature while its potential
    couples to an electrical wall region on the same mesh.

    Options
    -------
    value : float | int
        Initial potential on the patch [V] (default `0`).
    Potnbr : str
        Name of the potential field of the neighbour region (default `Pot`).
    sampleRegion : str
        Region of the neighbour (own sampling). Default `None`: the neighbour
        of the mapped patch.
    samplePatch : str
        Patch of the neighbour (own sampling), with `sampleRegion`.
    sampleMode : str {"nearestPatchFace", "nearestPatchFaceAMI"}
        Sampling mode of the own sampling (default `None`, i.e. the
        condition's default `nearestPatchFace`).
    coupleGroup : str
        Patch group that selects the neighbour patch and region (own
        sampling), instead of `sampleRegion` and `samplePatch`.
    relaxation : str {"none", "IQN-ILS"}
        Relaxation of the neighbour potential between the sweeps of a time
        step, by interface quasi-Newton (default `None`, not written:
        `none`). Set it on the fluid side only, with `picardLoopNoFluid` and
        `tightPotentialCoupling` in both regions (`MHDOptions` of the fluid
        and `ElectricalConductionOptions` of the wall): without it in the
        wall, the wall potential is solved once per time step. The condition
        then also prints a coupling residual, on which the loop can stop.
        Each relaxed patch has its own update, which converges more slowly
        than one joint update: where the mesh allows it, couple a field
        through one patch (it may hold several walls). The entries below are
        read only with `IQN-ILS`; the API refuses them otherwise.
    initialRelaxation : float
        Factor of the updates without secant information (default `None`:
        1). Positive.
    maxColumns : int
        Largest number of secant columns (default `None`: 50); at most half
        the number of faces of the patch are used. Not negative.
    filterTolerance : float
        A column is dropped if the part of it that the newer columns do not
        describe is below this fraction of its norm (default `None`: 0.01).
        Between 0 and 1.
    reuseSteps : int
        Keep the columns of this many earlier time steps, within
        `maxColumns` (default `None`: 0). Not negative. If no condition
        fixes the potential, set `freeLevel` too: the level drifts otherwise
        (the solver warns). The cost of an update grows with the square of
        the number of columns.
    freeLevel : bool
        The level of the potential is free: no condition of the two fields
        fixes it (default `None`: false). The part of the residual that no
        iteration removes, set by the net current that enters the two
        regions through their other boundaries ("current imbalance" in the
        log), is then left out of the relaxation and of the coupling
        residual; for large 3-D interfaces, with `reuseSteps`. The run stops
        with an error if a condition of either field fixes a value, or if a
        field has more than one coupled patch. Not checked: the fluid and
        the walls of the patch must form one connected conductor (else the
        coupling stalls as without `freeLevel`). The removed part is
        invariant only for converged solves, conditions on the other
        patches that do not depend on the interface potential, the same
        conductivities in the two solves of a sweep (not so with sigma(T)
        updated between them) and matching faces (not so with
        `nearestPatchFaceAMI` on faces that do not match); otherwise it
        drifts a little. See the class page,
        :ref:`electricallyCoupledMixed <electricallyCoupledMixedFvPatchScalarField>`.

    Notes
    -----
    The neighbour patch must coincide with this patch: offsets are not
    supported. The conductivities are the fields `sigma` of the two regions
    (their `sigmaProperties`).
    """

    def __init__(
            self,
            value: float | int=0,
            Potnbr: str="Pot",
            sampleRegion: str=None,
            samplePatch: str=None,
            sampleMode: str=None,
            coupleGroup: str=None,
            relaxation: str=None,
            initialRelaxation: float | int=None,
            maxColumns: int=None,
            filterTolerance: float | int=None,
            reuseSteps: int=None,
            freeLevel: bool=None,
        ):
        super().__init__(type="electricallyCoupledMixed", value=value)

        self.Potnbr = Potnbr
        self.sampleRegion = sampleRegion
        self.samplePatch = samplePatch
        self.sampleMode = sampleMode
        self.coupleGroup = coupleGroup
        self.relaxation = relaxation
        self.initialRelaxation = initialRelaxation
        self.maxColumns = maxColumns
        self.filterTolerance = filterTolerance
        self.reuseSteps = reuseSteps
        self.freeLevel = freeLevel
        self.check()

    def check(self) -> None:
        """
        Stop on an incomplete own sampling, and on a relaxation entry without
        `relaxation="IQN-ILS"` (the condition would ignore it, with a
        warning). Called at construction and when the field is written.
        """
        if (self.relaxation != "IQN-ILS"):
            unread = [key for key in _RELAXATION_OPTIONS if getattr(self, key) is not None]
            if unread:
                raise ValueError(
                    f"electricallyCoupledMixed: {', '.join(unread)} read only with "
                    f"relaxation 'IQN-ILS', not '{self.relaxation or 'none'}'")
        if (self.coupleGroup is None
                and (self.sampleRegion is None) != (self.samplePatch is None)):
            raise ValueError(
                "electricallyCoupledMixed: own sampling needs both "
                "sampleRegion and samplePatch (or coupleGroup)")
        if (self.sampleMode is not None and self.coupleGroup is None
                and self.sampleRegion is None):
            raise ValueError(
                "electricallyCoupledMixed: sampleMode selects own sampling: "
                "also give sampleRegion and samplePatch (or coupleGroup)")


    @property
    def is_own_sampling(self) -> bool:
        """True if the neighbour is given in the field entry."""
        return (
            self.sampleRegion is not None
            or self.samplePatch is not None
            or self.sampleMode is not None
            or self.coupleGroup is not None
        )

    @property
    def Potnbr(self):
        return self._Potnbr

    @Potnbr.setter
    def Potnbr(self, Potnbr) -> None:
        check_type("Potnbr", Potnbr, str)
        self._Potnbr = Potnbr
        self.__setitem__('Potnbr', Potnbr)

    @property
    def sampleRegion(self):
        return self._sampleRegion

    @sampleRegion.setter
    def sampleRegion(self, sampleRegion) -> None:
        check_type("sampleRegion", sampleRegion, str, none_ok=True)
        self._sampleRegion = sampleRegion
        if (sampleRegion is not None):
            self.__setitem__('sampleRegion', sampleRegion)
        else:
            self.pop('sampleRegion', None)

    @property
    def samplePatch(self):
        return self._samplePatch

    @samplePatch.setter
    def samplePatch(self, samplePatch) -> None:
        check_type("samplePatch", samplePatch, str, none_ok=True)
        self._samplePatch = samplePatch
        if (samplePatch is not None):
            self.__setitem__('samplePatch', samplePatch)
        else:
            self.pop('samplePatch', None)

    @property
    def sampleMode(self):
        return self._sampleMode

    @sampleMode.setter
    def sampleMode(self, sampleMode) -> None:
        check_type("sampleMode", sampleMode, str, none_ok=True)
        if (sampleMode is not None):
            check_value("sampleMode", sampleMode, _COUPLED_SAMPLE_MODE_TYPES)
            self.__setitem__('sampleMode', sampleMode)
        else:
            self.pop('sampleMode', None)
        self._sampleMode = sampleMode

    @property
    def coupleGroup(self):
        return self._coupleGroup

    @coupleGroup.setter
    def coupleGroup(self, coupleGroup) -> None:
        check_type("coupleGroup", coupleGroup, str, none_ok=True)
        self._coupleGroup = coupleGroup
        if (coupleGroup is not None):
            self.__setitem__('coupleGroup', coupleGroup)
        else:
            self.pop('coupleGroup', None)

    def _set_entry(self, key, value) -> None:
        """Write `key` if `value` is not None, remove it otherwise."""
        if (value is not None):
            self.__setitem__(key, value)
        else:
            self.pop(key, None)

    @property
    def relaxation(self):
        return self._relaxation

    @relaxation.setter
    def relaxation(self, relaxation) -> None:
        check_type("relaxation", relaxation, str, none_ok=True)
        if (relaxation is not None):
            check_value("relaxation", relaxation, _RELAXATION_TYPES)
        self._relaxation = relaxation
        self._set_entry('relaxation', relaxation)

    @property
    def initialRelaxation(self):
        return self._initialRelaxation

    @initialRelaxation.setter
    def initialRelaxation(self, initialRelaxation) -> None:
        _check_number("initialRelaxation", initialRelaxation, (float, int))
        if (initialRelaxation is not None):
            check_positive("initialRelaxation", initialRelaxation, is_strict=True)
        self._initialRelaxation = initialRelaxation
        self._set_entry('initialRelaxation', initialRelaxation)

    @property
    def maxColumns(self):
        return self._maxColumns

    @maxColumns.setter
    def maxColumns(self, maxColumns) -> None:
        _check_number("maxColumns", maxColumns, int)
        if (maxColumns is not None):
            check_positive("maxColumns", maxColumns)
        self._maxColumns = maxColumns
        self._set_entry('maxColumns', maxColumns)

    @property
    def filterTolerance(self):
        return self._filterTolerance

    @filterTolerance.setter
    def filterTolerance(self, filterTolerance) -> None:
        _check_number("filterTolerance", filterTolerance, (float, int))
        if (filterTolerance is not None and not 0 < filterTolerance < 1):
            raise ValueError(
                f"filterTolerance must be between 0 and 1, found {filterTolerance}")
        self._filterTolerance = filterTolerance
        self._set_entry('filterTolerance', filterTolerance)

    @property
    def reuseSteps(self):
        return self._reuseSteps

    @reuseSteps.setter
    def reuseSteps(self, reuseSteps) -> None:
        _check_number("reuseSteps", reuseSteps, int)
        if (reuseSteps is not None):
            check_positive("reuseSteps", reuseSteps)
        self._reuseSteps = reuseSteps
        self._set_entry('reuseSteps', reuseSteps)

    @property
    def freeLevel(self):
        return self._freeLevel

    @freeLevel.setter
    def freeLevel(self, freeLevel) -> None:
        check_type("freeLevel", freeLevel, bool, none_ok=True)
        self._freeLevel = freeLevel
        self._set_entry('freeLevel', freeLevel)
