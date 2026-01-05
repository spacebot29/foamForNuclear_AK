# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import offbeat_define
from foamForNuclear.common import OffbeatDict

@offbeat_define
class ConductivityModel(OffbeatDict):
    TYPE: ClassVar[str] = 'conductivity'

Conductivity = ConductivityModel  # alias

@offbeat_define
class Constant(Conductivity):
    """
    Options
    -------
    value : scalar
        Constant thermal conductivity value [W/m/K].
        (required: True)
    """
    TYPE: ClassVar[str] = 'constant'
    value: float | int

@offbeat_define
class UO2Matpro(Conductivity):
    """
    Options
    -------
    burnupName : word
        Name of the burnup field looked up in the mesh.
        (default: 'Bu'; required: False)

    GdContent : scalar
        Initial gadolinium content used by the correlation.
        Optional override. If not provided here, the value is read from the
        material base dictionary (preferred).
        (required: False)

    densityFraction : scalar
        Fraction of theoretical density.
        Optional override. If not provided here, the value is read from the
        material base dictionary (preferred).
        (required: False)

    par1 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 0.0452; required: False)

    par2 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 0.000246; required: False)

    par3 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 0.00187; required: False)

    par4 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 1.1599; required: False)

    par5 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 0.9; required: False)

    par6 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 0.04; required: False)

    par7 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 0.038; required: False)

    par8 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 0.28; required: False)

    par9 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 396.0; required: False)

    par10 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 6380.0; required: False)

    par11 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: '3.5e9'; required: False)

    par12 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 2.0; required: False)

    par13 : scalar
        Optional correlation parameter override (retro-compatibility).
        (default: 16360.0; required: False)
    """
    TYPE: ClassVar[str] = 'UO2Matpro'
    burnupName: str = 'Bu'
    GdContent: float | int | None = None
    densityFraction: float | int | None = None
    par1: float | int = 0.0452
    par2: float | int = 0.000246
    par3: float | int = 0.00187
    par4: float | int = 1.1599
    par5: float | int = 0.9
    par6: float | int = 0.04
    par7: float | int = 0.038
    par8: float | int = 0.28
    par9: float | int = 396.0
    par10: float | int = 6380.0
    par11: float | int = 3.5e9
    par12: float | int = 2.0
    par13: float | int = 16360.0

@offbeat_define
class Molybdenum(Conductivity):
    """
    Options
    -------
    par1 : scalar
        Quadratic coefficient in the correlation.
        (default: 9.128e-06; required: False)

    par2 : scalar
        Linear coefficient in the correlation.
        (default: 0.04945; required: False)

    par3 : scalar
        Constant term in the correlation.
        (default: 152; required: False)
    """
    TYPE: ClassVar[str] = 'Molybdenum'
    par1: float | int = 9.128e-06
    par2: float | int = 0.04945
    par3: float | int = 152.0

@offbeat_define
class UO2Nfir(Conductivity):
    """
    Options
    -------
    burnupName : word
        Name of the burnup field looked up in the mesh.
        (default: 'Bu'; required: False)

    densityFraction : scalar
        Optional override of the fuel fraction of theoretical density used for the
        porosity correction.

        If not provided in the `conductivity` sub-dictionary, it is read from the
        material base/composition dictionary (recommended place).
        (required: False)

    GdContent : scalar
        Optional override of the initial gadolinium content used by the model.

        If not provided in the `conductivity` sub-dictionary, it is read from the
        material base/composition dictionary (recommended place).
        (required: False)
    """
    TYPE: ClassVar[str] = 'UO2Nfir'
    burnupName: str = 'Bu'
    densityFraction: float | int | None = None
    GdContent: float | int | None = None

@offbeat_define
class BufferParfume(Conductivity):
    """
    Options
    -------
    densityName : word
        Name of the density field looked up in the mesh.
        (default: 'rho'; required: False)

    initialDensity : scalar
        Initial density of the buffer material used by the model.
        (default: 1000.0; required: False)

    theoreticalDensity : scalar
        Theoretical density of the buffer material.

        Optional override: if not provided in the `conductivity` sub-dictionary,
        it is read from the material base/composition dictionary (recommended).
        (required: False)

    initialConductivity : scalar
        Initial thermal conductivity of the buffer material.
        (default: 0.5; required: False)

    theoreticalConductivity : scalar
        Thermal conductivity at theoretical density.
        (default: 4.0; required: False)
    """
    TYPE: ClassVar[str] = 'BufferParfume'
    densityName: str = 'rho'
    initialDensity: float | int = 1000.0
    theoreticalDensity: float | int | None = None
    initialConductivity: float | int = 0.5
    theoreticalConductivity: float | int = 4.0

@offbeat_define
class SiCParfume(Conductivity):
    """
    Options
    -------
    par1 : scalar
        Correlation parameter.
        (default: 17885.0; required: False)

    par2 : scalar
        Correlation parameter.
        (default: 2.0; required: False)
    """
    TYPE: ClassVar[str] = 'SiCParfume'
    par1: float | int = 17885.0
    par2: float | int = 2.0

@offbeat_define
class ZircaloyRelap(Conductivity):
    """
    Options
    -------
    par1 : scalar
        Correlation parameter.
        (default: 7.51; required: False)

    par2 : scalar
        Correlation parameter.
        (default: 0.0209; required: False)

    par3 : scalar
        Correlation parameter.
        (default: 1.45e-05; required: False)

    par4 : scalar
        Correlation parameter.
        (default: 7.67e-09; required: False)
    """
    TYPE: ClassVar[str] = 'ZircaloyRelap'
    par1: float | int = 7.51
    par2: float | int = 0.0209
    par3: float | int = 1.45e-05
    par4: float | int = 7.67e-09

@offbeat_define
class HastelloyNSwindeman(Conductivity):
    """
    Options
    -------
    par1 : scalar
        Constant term of the conductivity correlation.
        (default: 8.431; required: False)

    par2 : scalar
        Linear temperature coefficient of the conductivity correlation.
        (default: 0.0205; required: False)
    """
    TYPE: ClassVar[str] = 'HastelloyNSwindeman'
    par1: float | int = 8.431
    par2: float | int = 0.0205

@offbeat_define
class Steel1515TiTobbe(Conductivity):
    """
    Options
    -------
    par1 : scalar
        Correlation constant term.
        (default: 13.95; required: False)

    par2 : scalar
        Linear temperature coefficient of the correlation.
        (default: 0.01163; required: False)
    """
    TYPE: ClassVar[str] = 'Steel1515TiTobbe'
    par1: float | int = 13.95
    par2: float | int = 0.01163

@offbeat_define
class UO2Ifa601(Conductivity):
    """
    Options
    -------
    burnupName : word
        Name of the burnup field used by the correlation.
        (default: 'Bu'; required: False)

    par1 : scalar
        Correlation parameter.
        (default: 40; required: False)

    par2 : scalar
        Correlation parameter.
        (default: 5; required: False)

    par3 : scalar
        Correlation parameter.
        (default: 0.24; required: False)

    par4 : scalar
        Correlation parameter.
        (default: 0.457; required: False)

    par5 : scalar
        Correlation parameter.
        (default: 0.00433; required: False)

    par6 : scalar
        Correlation parameter.
        (default: 0.11; required: False)

    par7 : scalar
        Correlation parameter.
        (default: 1.32e-05; required: False)

    par8 : scalar
        Correlation parameter.
        (default: 0.00188; required: False)
    """
    TYPE: ClassVar[str] = 'UO2Ifa601'
    burnupName: str = 'Bu'
    par1: float | int = 40.0
    par2: float | int = 5.0
    par3: float | int = 0.24
    par4: float | int = 0.457
    par5: float | int = 0.00433
    par6: float | int = 0.11
    par7: float | int = 1.32e-05
    par8: float | int = 0.00188

@offbeat_define
class UPuO2Brancheria(Conductivity):
    """
    Options
    -------
    densityFraction : scalar
        Initial fraction of theoretical density used to derive porosity when no
        porosity field is available.

        Optional override: if not provided here, it is expected in the material
        base/composition dictionary.
        (default: 0.945; required: False)
    """
    TYPE: ClassVar[str] = 'UPuO2Brancheria'
    densityFraction: float | int = 0.945

@offbeat_define
class UPuO2Kato(Conductivity):
    """
    Options
    -------
    densityFraction : scalar
        Fraction of theoretical density used by the correlation.

        Optional override: if not provided here, it is expected in the material
        base/composition dictionary.
        (default: 0.95; required: False)
    """
    TYPE: ClassVar[str] = 'UPuO2Kato'
    densityFraction: float | int = 0.95

@offbeat_define
class UPuO2LanningBeyer(Conductivity):
    """
    Options
    -------
    densityFraction : scalar
        Fraction of theoretical density used by the correlation.

        Optional override: if not provided here, it is expected in the material
        base/composition dictionary.
        (default: 0.95; required: False)
    """
    TYPE: ClassVar[str] = 'UPuO2LanningBeyer'
    densityFraction: float | int = 0.95

@offbeat_define
class MaUPuO2Magni(Conductivity):
    """
    Options
    -------
    densityFraction : scalar
        Fraction of theoretical density used by the correlation.

        Optional override: if not provided here, it is expected in the material
        base/composition dictionary.
        (default: 0.95; required: False)
    """
    TYPE: ClassVar[str] = 'MaUPuO2Magni'
    densityFraction: float | int = 0.95

@offbeat_define
class UPuO2Philipponeau(Conductivity):
    """
    Options
    -------
    densityFraction : scalar
        Fraction of theoretical density used by the correlation.

        Optional override: if not provided here, it is expected in the material
        base/composition dictionary.
        (default: 0.95; required: False)
    """
    TYPE: ClassVar[str] = 'UPuO2Philipponeau'
    densityFraction: float | int = 0.95
