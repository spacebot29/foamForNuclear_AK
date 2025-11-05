from foamForNuclear.checkvalue import check_type, check_value
from .boundaryCondition import Patch
from foamForNuclear.common import Table, List


_REGION_COUPLED_TYPES = {"regionCoupledOFFBEAT"}


class ResistiveGap(Patch):
    """
    Coupled boundary condition for modeling the presence of an fixed gap
    conductance between two bodies. The gap conductance is taken as input
    from the user.

    Warning: This boundary condition assumes that the same boundary condition is applied to a
    pair of `regionCoupledOFFBEAT` patches, which are coupled using the AMI
    (Arbitrary Mesh Interface) mapping algorithm.

    Parameters
    ----------
    patchType : str
        Specifies the type of underlying fvPatch and must be set to
        `regionCoupledOFFBEAT`.
    kappa : str
        The name of the conductivity field (default to `k`, which is the field
        name for conductivity used by the OFFBEAT material class).
    alpha
        Fixed gap conductance field.
    value : float
        Specifies the initial value of the patch temperature field.
    """

    def __init__(
            self,
            value: float,
            coupled: bool=True,
            patchType: str="regionCoupledOFFBEAT",
            kappa: str="k",
            alpha: float | int =5000
        ):
        super().__init__(type="resistiveGap", value=value)

        self.patchType = patchType
        self.kappa = kappa
        self.coupled = coupled
        self.alpha = alpha


    def __repr__(self, depth = 0):
        self.__setitem__('patchType', self.patchType)
        self.__setitem__('kappa', self.kappa)
        self.__setitem__('coupled', self.coupled)
        self.__setitem__('alpha', f"uniform {self.alpha}")

        return super().__repr__(depth)


    @property
    def patchType(self):
        return self._patchType

    @patchType.setter
    def patchType(self, patchType) -> None:
        check_type("patchType", patchType, str)
        check_value("patchType", patchType, _REGION_COUPLED_TYPES)
        self._patchType = patchType


    @property
    def kappa(self):
        return self._kappa

    @kappa.setter
    def kappa(self, kappa) -> None:
        check_type("kappa", kappa, str)
        self._kappa = kappa

    @property
    def coupled(self):
        return self._coupled

    @coupled.setter
    def coupled(self, coupled) -> None:
        check_type("coupled", coupled, bool)
        self._coupled = coupled

    @property
    def alpha(self):
        return self._alpha

    @alpha.setter
    def alpha(self, alpha) -> None:
        check_type("alpha", alpha, (int, float), none_ok=True)
        self._alpha = alpha
        if (alpha is not None):
            self.__setitem__('alpha', f"uniform {alpha}")