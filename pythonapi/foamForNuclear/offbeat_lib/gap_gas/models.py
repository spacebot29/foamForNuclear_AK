# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict

from foamForNuclear.timeProfile import OffbeatTimeProfile

@ffn_define
class GapGasModel(FoamForNuclearDict):
    """
    Base gap gas model class. It neglects the presence of any gap gas.
    No gas pressure, composition, or thermal transport through the gap is modeled.
    """
    TYPE: ClassVar[str] = 'none'

@ffn_define
class Frapcon(GapGasModel):
    """
    Gap gas model that computes gap gas composition, pressure, temperature,
    and volume using correlations derived from the FRAPCON 4.0 manual.

    The gap gas state at the initial time (pressure and composition) must
    be separately provided via the `gapGas` file.

    The model assumes:
    - ideal gas behavior,
    - multiple free-volume regions (gap, plena, central hole, cracks),
    - instantaneous pressure equalization over the entire free volume.


    Options
    -------
    gapPatches : list[word]
        Patches defining the fuel–cladding gap (e.g. `fuelOuter cladInner`).
        (required: True)

    holePatches : list[word]
        Patches defining internal fuel holes.
        (default: []; required: False)

    topFuelPatches : list[word]
        Patches at the top of the fuel stack.
        (required: False)

    bottomFuelPatches : list[word]
        Patches at the bottom of the fuel stack.
        (required: False)

    gapVolumeOffset : scalar
        Offset applied to the initial gap volume (m³). Set to 0.0 if no offset
        is needed.
        (required: True)

    gasReserveVolume : scalar
        Volume of any reserve gas reservoir (m³). Set to 0.0 if none.
        (required: True)

    gasReserveTemperature : scalar
        Temperature of the reserve gas (K). Only required when
        gasReserveVolume > 0 and gasReserveTemperatureList is not provided.
        (required: False)

    gasReserveTemperatureList : table
        Time-dependent table for reserve gas temperature.
        If present, it overrides gasReserveTemperature.
        (required: False)

    includeCentralHole : bool
        Include fuel central hole volume in the free volume calculation.
        (default: True; required: False)

    relocationName : word
        Name of the volumetric strain field used to account for fuel relocation
        when computing the effective gap volume.
        (default: 'epsilonRelocation'; required: False)

    speciesW : dictionary[str, scalar]
        Override the default molecular weights (g/mol) for individual gas
        species. If not provided, built-in values are used.
        (required: False)

    conductivity_A : dictionary[str, scalar]
        Override the A coefficient in the per-species thermal conductivity
        correlation (lambda = A*T^B).
        (required: False)

    conductivity_B : dictionary[str, scalar]
        Override the B exponent in the per-species thermal conductivity
        correlation (lambda = A*T^B).
        (required: False)
    """
    TYPE: ClassVar[str] = 'Frapcon'
    gapPatches: list[str]
    gapVolumeOffset: float | int
    gasReserveVolume: float | int
    holePatches: list[str] = field(factory=list)
    topFuelPatches: list[str] | None = None
    bottomFuelPatches: list[str] | None = None
    gasReserveTemperature: float | int | None = None
    gasReserveTemperatureList: OffbeatTimeProfile | None = None
    includeCentralHole: bool = True
    relocationName: str = 'epsilonRelocation'
    speciesW: dict[str, float] | None = None
    conductivity_A: dict[str, float] | None = None
    conductivity_B: dict[str, float] | None = None

@ffn_define
class TimeTabulated(GapGasModel):
    """
    Gap gas model class that prescribes time-dependent gap gas
    composition and pressure from externally provided data.

    This model is intended for coupling with external fuel performance codes
    or for replaying precomputed gap gas histories. Pressure and composition
    are fully determined by the tabulated histories; the gapGas file is
    only needed to declare the initial species names in massFractions.


    Options
    -------
    timePoints : list[scalar]
        Time points corresponding to the tabulated gap gas data.
        (required: True)

    gapPressures : list[scalar]
        Gap gas pressures corresponding to timePoints (Pa).
        (required: True)

    Ar : list[scalar]
        Argon mass fraction history.
        (required: True)

    He : list[scalar]
        Helium mass fraction history.
        (required: True)

    Kr : list[scalar]
        Krypton mass fraction history.
        (required: True)

    Ne : list[scalar]
        Neon mass fraction history.
        (required: True)

    Rn : list[scalar]
        Radon mass fraction history.
        (required: True)

    Xe : list[scalar]
        Xenon mass fraction history.
        (required: True)

    timeInterpolationMethod : word
        Time interpolation scheme between tabulated values.
        (default: 'linear'; required: False)

    outOfBoundsMethod : word
        Behaviour when simulation time falls outside the timePoints range.
        'error' (default) aborts; 'clamp' uses the nearest boundary value.
        (default: 'error'; required: False)

    speciesW : dictionary[str, scalar]
        Override the default molecular weights (g/mol) for individual gas
        species. If not provided, built-in values are used.
        (required: False)

    conductivity_A : dictionary[str, scalar]
        Override the A coefficient in the per-species thermal conductivity
        correlation (lambda = A*T^B).
        (required: False)

    conductivity_B : dictionary[str, scalar]
        Override the B exponent in the per-species thermal conductivity
        correlation (lambda = A*T^B).
        (required: False)
    """
    TYPE: ClassVar[str] = 'timeTabulated'
    timePoints: list[float | int]
    gapPressures: list[float | int]
    Ar: list[float | int]
    He: list[float | int]
    Kr: list[float | int]
    Ne: list[float | int]
    Rn: list[float | int]
    Xe: list[float | int]
    timeInterpolationMethod: str = 'linear'
    outOfBoundsMethod: str = 'error'
    speciesW: dict[str, float] | None = None
    conductivity_A: dict[str, float] | None = None
    conductivity_B: dict[str, float] | None = None

# === MANUAL BEGIN ===
@ffn_define
class TRISO(GapGasModel):
    """
    Gap gas model class that computes gas composition, volume, temperature, and
    pressure for TRISO fuel configurations.

    The gap gas state at the initial time (pressure and composition) must
    be separately provided via the gapGas file.

    The model is similar to the Frapcon gap gas model in terms of free volume
    decomposition and volume estimation from bounding surfaces (see Frapcon
    documentation for the gap volume algorithm). The gas follows the ideal gas
    law or the Redlich-Kwong equation of state.


    Options
    -------
    gapPatches : list[word]
        Patches defining the TRISO gap (e.g. bufferOuter ipycInner).
        (required: True)

    gapVolumeOffset : scalar
        Offset applied to the initial gap volume (m³). Set to 0.0 if no offset.
        (required: True)

    gasReserveVolume : scalar
        Volume of any reserve gas reservoir (m³). Set to 0.0 if none.
        (required: True)

    heatSourceName : word
        Name of the volumetric heat source field used for CO production.
        (default: 'Q'; required: False)

    COProductionModel : word
        CO production model: 'Proksch' (default), 'GA' or 'none' (no CO).
        (default: 'Proksch'; required: False)

    recoilRange : scalar
        Fission fragment range in the kernel (m). A fraction 3x/4 - x^3/16,
        x = recoilRange/kernel radius, of the Xe and Kr produced goes directly
        to the buffer; the rest follows the fgr model release. 0: no recoil.
        (default: 0.0; required: False)

    gapOverlap : bool
        If true, a negative gap volume (buffer outer surface beyond the IPyC
        inner surface) is kept and subtracted from the buffer pores: free volume
        = IPyC cavity - kernel - buffer solid. For a buffer without contact.
        (default: False; required: False)

    fissionFractionU : scalar
        Fraction of fissions in U-235 (Proksch cap 0.40 fU + 0.85 fPu).
        (default: 1.0; required: False)

    fissionFractionPu : scalar
        Fraction of fissions in Pu-239 and Pu-241 (Proksch cap).
        (default: 0.0; required: False)

    equationOfState : word
        Equation of state of the gas: 'idealGas' (default) or 'RedlichKwong'.
        (default: 'idealGas'; required: False)

    criticalTemperature : dictionary[str, scalar]
        Override the default critical temperatures (K) for RedlichKwong.
        (required: False)

    criticalPressure : dictionary[str, scalar]
        Override the default critical pressures (Pa) for RedlichKwong.
        (required: False)

    bufferPorosity : scalar
        Constant porosity of the buffer layer. If not given, the buffer gas
        volume is the current buffer volume minus the buffer mass over the
        theoreticalDensity of the buffer material.
        (required: False)

    bufferZones : word
        Name of the cellZone corresponding to the buffer material.
        (default: 'Buffer'; required: False)

    kernelZones : word
        Name of the cellZone corresponding to the fuel kernel material.
        (default: 'Kernel'; required: False)

    OuterPatch : word
        Name of the outer boundary patch of the TRISO particle, used by the
        Proksch CO production model.
        (default: 'outer'; required: False)

    gasReserveTemperature : scalar
        Temperature of the reserve gas (K). Only required when
        gasReserveVolume > 0 and gasReserveTemperatureList is not provided.
        (required: False)

    gasReserveTemperatureList : table
        Optional time-dependent table for reserve gas temperature.
        If present, it overrides gasReserveTemperature.
        (required: False)

    speciesW : dictionary[str, scalar]
        Override the default molecular weights (g/mol) for individual gas
        species. If not provided, built-in values are used.
        (required: False)

    conductivity_A : dictionary[str, scalar]
        Override the A coefficient in the per-species thermal conductivity
        correlation (lambda = A*T^B).
        (required: False)

    conductivity_B : dictionary[str, scalar]
        Override the B exponent in the per-species thermal conductivity
        correlation (lambda = A*T^B).
        (required: False)
    """
    TYPE: ClassVar[str] = 'TRISO'
    gapPatches: list[str]
    gapVolumeOffset: float | int
    gasReserveVolume: float | int
    heatSourceName: str = 'Q'
    COProductionModel: str = 'Proksch'
    recoilRange: float | int = 0.0
    gapOverlap: bool = False
    fissionFractionU: float | int = 1.0
    fissionFractionPu: float | int = 0.0
    equationOfState: str = 'idealGas'
    criticalTemperature: dict[str, float] | None = None
    criticalPressure: dict[str, float] | None = None
    bufferPorosity: float | int | None = None
    bufferZones: str = 'Buffer'
    kernelZones: str = 'Kernel'
    OuterPatch: str = 'outer'
    gasReserveTemperature: float | int | None = None
    gasReserveTemperatureList: OffbeatTimeProfile | None = None
    speciesW: dict[str, float] | None = None
    conductivity_A: dict[str, float] | None = None
    conductivity_B: dict[str, float] | None = None
# === MANUAL END ===
