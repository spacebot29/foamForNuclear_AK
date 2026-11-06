import attr
from attr import define, field

from foamForNuclear.common import OpenFOAMDict, Polynome
from .thermophysicalProperty import BaseThermophysicalProperty, ThermoType

from foamForNuclear._attrs_tools import auto_type_validator


def _to_polynome(value) -> Polynome:
    """A number (constant property) or up to 8 coefficients a_0 ... a_7."""
    if isinstance(value, Polynome):
        return value
    if isinstance(value, bool):
        raise TypeError(f"Expected a number or a list of coefficients, got {value!r}")
    if isinstance(value, (int, float)):
        return Polynome([value])
    if isinstance(value, (list, tuple)):
        if not (1 <= len(value) <= 8):
            raise ValueError(f"Give 1 to 8 polynomial coefficients, got {len(value)}")
        return Polynome(list(value))
    raise TypeError(f"Expected a number or a list of coefficients, got {type(value).__name__}")


@define(
    slots=True,
    on_setattr=[
        attr.setters.convert,
        attr.setters.validate,
    ],
    field_transformer=auto_type_validator,
    repr=False,
)
class LiquidPolynomial(BaseThermophysicalProperty):
    """
    Incompressible liquid whose density, heat capacity, viscosity and thermal
    conductivity are polynomials of the temperature (up to 8 coefficients
    a_0 ... a_7, property = sum a_i T^i, T in K): `heRhoThermo` with
    `icoPolynomial`, `hPolynomial` and `polynomial` transport. A single
    number gives a constant property. Generic: no material data is built in.

    Parameters
    ----------
    region : str
        Name of the region.
    ext : str
        Extension at the end of the file, e.g `".liquid"` (default `""`).
    molWeight : float | int
        Molar mass [g/mol].
    rho : float | int | list[float]
        Density [kg/m^3] (`rhoCoeffs<8>`).
    Cp : float | int | list[float]
        Specific heat capacity [J/kg/K] (`CpCoeffs<8>`).
    mu : float | int | list[float]
        Dynamic viscosity [Pa s] (`muCoeffs<8>`).
    kappa : float | int | list[float]
        Thermal conductivity [W/m/K] (`kappaCoeffs<8>`).
    Hf : float | int
        Heat of formation (default `0`).
    Sf : float | int
        Standard entropy (default `0`).
    pRef : float | int
        Reference pressure written at the top level of the file (default
        `None`: not written; none of these models reads it).
    description : str
        Comment written in the file (default `None`).

    Examples
    --------
    A PbLi-like liquid metal with constant properties ::

        ffn.thermo.LiquidPolynomial(
            molWeight=207, rho=9402, Cp=192.45, mu=1.8e-3, kappa=14.5)
    """
    region: str = ""
    ext: str = ""

    molWeight: float | int = 1
    rho: Polynome = field(factory=lambda: Polynome([1000]), converter=_to_polynome)
    Cp: Polynome = field(factory=lambda: Polynome([1000]), converter=_to_polynome)
    mu: Polynome = field(factory=lambda: Polynome([1e-3]), converter=_to_polynome)
    kappa: Polynome = field(factory=lambda: Polynome([1]), converter=_to_polynome)
    Hf: float | int = 0
    Sf: float | int = 0
    pRef: float | int | None = None
    description: str | None = None

    thermoType: ThermoType = field(init=False)

    def __attrs_post_init__(self):
        BaseThermophysicalProperty.__init__(self, self.region, ext=self.ext)

        self.thermoType = ThermoType(
            type="heRhoThermo",
            mixture="pureMixture",
            transport="polynomial",
            thermo="hPolynomial",
            equationOfState="icoPolynomial",
            specie="specie",
            energy="sensibleEnthalpy",
        )

    def update_mixture(self):
        # The coefficient lists are written inline, "(a0 ... a7)"
        inline = lambda poly: repr(poly).strip()
        self.mixture = OpenFOAMDict({
            "specie": OpenFOAMDict({
                "molWeight": self.molWeight
            }),
            "equationOfState": OpenFOAMDict({
                "rhoCoeffs<8>": inline(self.rho)
            }),
            "thermodynamics": OpenFOAMDict({
                "CpCoeffs<8>": inline(self.Cp),
                "Hf": self.Hf,
                "Sf": self.Sf
            }),
            "transport": OpenFOAMDict({
                "muCoeffs<8>": inline(self.mu),
                "kappaCoeffs<8>": inline(self.kappa)
            }),
        })
