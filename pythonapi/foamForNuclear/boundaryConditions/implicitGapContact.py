import numpy as np
from foamForNuclear.checkvalue import check_type, check_value
from foamForNuclear.common import Vector
from .boundaryCondition import Patch

_REGION_COUPLED_TYPES = {"regionCoupledOFFBEAT"}
_METHOD_TYPES = {"implicitPenalty", "augmentedLagrangian"}

class ImplicitGapContact(Patch):
    """
    Coupled contact boundary condition for displacement, using an **implicit**
    penalty formulation.

    The `ImplicitGapContact` fvPatchField is selected in the patch subdictionary
    inside the `boundaryField` of the displacement field. It is intended to be
    used on a *pair* of `regionCoupledOFFBEAT` patches coupled via AMI.

    The normal contact pressure is enforced with a penalty method. Optional friction
    can be activated via a Coulomb friction coefficient and a separate penalty scaling
    for tangential forces. A constant offset can be applied to the computed gap width.

    Options
    -------
    value : list | Vector
        Initial displacement value on the patch.
        (required: True)

    patchType : word
        Type of the underlying fvPatch. Must be set to `regionCoupledOFFBEAT`.
        (default: regionCoupledOFFBEAT; required: False)

    penaltyFactor : scalar
        Penalty scale factor for the normal contact pressure. Controls the balance
        between penetration and convergence. Larger values correspond to stiffer
        contacts.
        Typical values: 0.01 to 1 (or larger for stiff contacts).
        (default: 0.1; required: False)

    penaltyFactorFriction : scalar
        Penalty scale factor for the frictional (tangential) forces.
        Typical values: 0.01 to 1.
        (default: 0.1; required: False)

    frictionCoefficient : scalar
        Coulomb friction coefficient between surfaces.
        (default: 0; required: False)

    offset : scalar
        Offset added to the computed gap width. A positive value increases the gap.
        (default: 0; required: False)

    glued : bool
        If true, treat the two surfaces as glued (attached), preventing relative
        motion across the interface.
        (default: False; required: False)

    relax : scalar
        Relaxation factor for gradient updates.
        (default: 1; required: False)

    method : word
        Algorithm for penalty factor adjustment. Either `implicitPenalty`
        (default penalty-based approach) or `augmentedLagrangian`, which
        gradually increases the penalty factor over iterations until
        penetration falls below the penetration tolerance -- allows smoother
        convergence at (and after) contact, but smaller initial
        `penaltyFactor` values should be used with it.
        (default: implicitPenalty; required: False)

    relativePenetrationTolerance : scalar
        Penetration threshold (relative to cell depth) used to smooth the
        contact transition -- used by both `augmentedLagrangian` and to ramp
        the penalty factor over a band in `implicitPenalty` instead of
        switching it instantly. The max of the relative and absolute
        tolerance is used. **Set to SMALL by default** (i.e. effectively a
        hard switch unless changed); a typical explicit value is 0.001-0.05.
        (default: SMALL; required: False)

    absolutePenetrationTolerance : scalar
        Same as relativePenetrationTolerance, but as an absolute value in m.
        (default: SMALL; required: False)

    maxFlips : int
        Maximum number of open/closed switches of a face within one time step
        (0: no limit). A face that has reached it keeps its last state until
        the next time step. Counted at every update of the contact (every
        displacement corrector).
        (default: 0; required: False)

    report : bool
        Print once per time step, for the previous (converged) step: closed
        area, maximum penetration, normal contact force and the number of
        face switches in each update.
        (default: True; required: False)

    pressure : scalar
        Initial/reference normal contact pressure.
        (default: 0; required: False)

    traction : list | Vector
        Initial tangential traction vector.
        (default: (0, 0, 0); required: False)
    """

    def __init__(
            self,
            value,
            patchType: str="regionCoupledOFFBEAT",
            penaltyFactor: float=0.1,
            penaltyFactorFriction: float=0.1,
            frictionCoefficient: float=0,
            offset: float=0,
            glued: bool=False,
            relax = 1,
            method: str="implicitPenalty",
            relativePenetrationTolerance: float=1e-15,
            absolutePenetrationTolerance: float=1e-15,
            maxFlips: int=0,
            report: bool=True,
            pressure: float=0,
            traction=[0, 0, 0],
        ):
        super().__init__(value=value)

        self.type="implicitGapContact"

        self.patchType = patchType
        self.penaltyFactor = penaltyFactor
        self.penaltyFactorFriction = penaltyFactorFriction
        self.frictionCoefficient = frictionCoefficient
        self.relax = relax
        self.offset = offset
        self.glued = glued
        self.method = method
        self.relativePenetrationTolerance = relativePenetrationTolerance
        self.absolutePenetrationTolerance = absolutePenetrationTolerance
        self.maxFlips = maxFlips
        self.report = report
        self.pressure = pressure
        self.traction = traction

    @property
    def patchType(self):
        return self._patchType

    @patchType.setter
    def patchType(self, patchType) -> None:
        check_type("patchType", patchType, str)
        check_value("patchType", patchType, _REGION_COUPLED_TYPES)
        self._patchType = patchType
        self.__setitem__('patchType', self.patchType)


    @property
    def penaltyFactor(self):
        return self._penaltyFactor

    @penaltyFactor.setter
    def penaltyFactor(self, penaltyFactor) -> None:
        check_type("penaltyFactor", penaltyFactor, (float, int))
        self._penaltyFactor = penaltyFactor
        self.__setitem__('penaltyFactor', self.penaltyFactor)


    @property
    def penaltyFactorFriction(self):
        return self._penaltyFactorFriction

    @penaltyFactorFriction.setter
    def penaltyFactorFriction(self, penaltyFactorFriction) -> None:
        check_type("penaltyFactorFriction", penaltyFactorFriction, (float, int))
        self._penaltyFactorFriction = penaltyFactorFriction
        self.__setitem__('penaltyFactorFriction', self.penaltyFactorFriction)


    @property
    def frictionCoefficient(self):
        return self._frictionCoefficient

    @frictionCoefficient.setter
    def frictionCoefficient(self, frictionCoefficient) -> None:
        check_type("frictionCoefficient", frictionCoefficient, (float, int))
        self._frictionCoefficient = frictionCoefficient
        self.__setitem__('frictionCoefficient', self.frictionCoefficient)


    @property
    def relax(self):
        return self._relax

    @relax.setter
    def relax(self, relax) -> None:
        check_type("relax", relax, (float, int))
        self._relax = relax
        self.__setitem__('relax', self.relax)


    @property
    def offset(self):
        return self._offset

    @offset.setter
    def offset(self, offset) -> None:
        check_type("offset", offset, (float, int))
        self._offset = offset
        self.__setitem__('offset', self.offset)


    @property
    def glued(self):
        return self._glued

    @glued.setter
    def glued(self, glued) -> None:
        check_type("glued", glued, bool)
        self._glued = glued
        self.__setitem__('glued', self.glued)


    @property
    def method(self):
        return self._method

    @method.setter
    def method(self, method) -> None:
        check_type("method", method, str)
        check_value("method", method, _METHOD_TYPES)
        self._method = method
        self.__setitem__('method', self.method)


    @property
    def relativePenetrationTolerance(self):
        return self._relativePenetrationTolerance

    @relativePenetrationTolerance.setter
    def relativePenetrationTolerance(self, relativePenetrationTolerance) -> None:
        check_type("relativePenetrationTolerance", relativePenetrationTolerance, (float, int))
        self._relativePenetrationTolerance = relativePenetrationTolerance
        self.__setitem__('relativePenetrationTolerance', self.relativePenetrationTolerance)


    @property
    def absolutePenetrationTolerance(self):
        return self._absolutePenetrationTolerance

    @absolutePenetrationTolerance.setter
    def absolutePenetrationTolerance(self, absolutePenetrationTolerance) -> None:
        check_type("absolutePenetrationTolerance", absolutePenetrationTolerance, (float, int))
        self._absolutePenetrationTolerance = absolutePenetrationTolerance
        self.__setitem__('absolutePenetrationTolerance', self.absolutePenetrationTolerance)


    @property
    def maxFlips(self):
        return self._maxFlips

    @maxFlips.setter
    def maxFlips(self, maxFlips) -> None:
        check_type("maxFlips", maxFlips, int)
        self._maxFlips = maxFlips
        self.__setitem__('maxFlips', self.maxFlips)


    @property
    def report(self):
        return self._report

    @report.setter
    def report(self, report) -> None:
        check_type("report", report, bool)
        self._report = report
        self.__setitem__('report', self.report)


    @property
    def pressure(self):
        return self._pressure

    @pressure.setter
    def pressure(self, pressure) -> None:
        check_type("pressure", pressure, (float, int))
        self._pressure = pressure
        self.__setitem__('pressure', f"uniform {self.pressure}")


    @property
    def traction(self):
        return self._traction

    @traction.setter
    def traction(self, traction) -> None:
        check_type("traction", traction, (list, tuple, Vector, np.ndarray))
        if isinstance(traction, (list, tuple, np.ndarray)):
            traction = Vector(traction[0], traction[1], traction[2])
        self._traction = traction
        self.__setitem__('traction', f"uniform {self.traction}")