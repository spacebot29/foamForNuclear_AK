# AUTO-GENERATED FILE. DO NOT EDIT BY HAND.
# Generated from OFFBEAT/OpenFOAM YAML docs + C++ TypeName/inheritance.

from __future__ import annotations
from typing import Any, ClassVar
from attrs import field
from foamForNuclear._attrs_tools import ffn_define
from foamForNuclear.common import FoamForNuclearDict

@ffn_define
class DamageModel(FoamForNuclearDict):
    """
    Base class for damage models. The base model has type `none`. When selected, damage is
    not modeled.
    """
    TYPE: ClassVar[str] = 'none'

Damage = DamageModel  # alias

@ffn_define
class IsotropicCracking(Damage):
    """
    Isotropic cracking damage model.

    The model supports alternative isotropic cracking formulations selected via
    `isotropicCrackingType`.


    Options
    -------
    isotropicCrackingType : word
        Choice of isotropic cracking formulation. Either `Barani` or `JankusWeeks`
        (default: 'Barani'; required: False)

    nCracksMax : scalar
        Maximum number of cracks (from 0 to 12) for the Barani model.
        If the JankusWeeks model is selected, this keyword is interepreted as the
        fixed number of cracks.
        (default: 12; required: False)
    """
    TYPE: ClassVar[str] = 'isotropicCracking'
    isotropicCrackingType: str = 'Barani'
    nCracksMax: float | int = 12.0

@ffn_define
class Mazars(Damage):
    """
    Mazars mu damage model (Mazars, Hamon and Grange, Mater. Struct. 48, 2015).
    Isotropic damage with separate tension (cracking) and compression
    (crushing) variables, so that stiffness is recovered when a crack closes.
    By default the parameters are the UO2 correlations of M. Reymond et al.;
    constant parameters can be given in the `parameters` subdictionary.

    Written fields: `damage`, `triaxialFactor`, `mazars::Yt`, `mazars::Yc` and
    `mazars::Y`.


    Options
    -------
    parameters : dict
        Constant model parameters, replacing the UO2 correlations. Keys (all
        required): `At`, `Bt`, `Ac`, `Bc`, `epsilonT0` and `epsilonC0`.
        (required: False)

    k : scalar
        Shape parameter of $A$ for mixed stress states, $k = A(r = 0.5)/A_t$
        (residual shear stress).
        (default: 1.0; required: False)

    excludeAxialCmpt : bool
        If true, excludes the axial stress/strain component from the equivalent
        strain used to drive damage.
        (default: False; required: False)

    relaxDamage : scalar
        Relaxation factor applied to the damage update.
        (default: 1.0; required: False)

    damageMax : scalar
        Maximum allowed value for damage variable.
        (default: 0.99; required: False)

    temperatureFragmentationThreshold : scalar
        Temperature threshold above which fragmentation starts.
        (default: 1500; required: False)

    equivalentStrainRateThreshold : bool
        Activate equivalent strain rate threshold criterion
        (default: False; required: False)

    strainRateThreshold : scalar
        Equivalent strain rate threshold (valid only if previous
        `equivalentStrainRateThreshold` is set to true)
        (default: 0.1; required: False)
    """
    TYPE: ClassVar[str] = 'mazars'
    parameters: dict[str, float | int] | None = None
    k: float | int = 1.0
    excludeAxialCmpt: bool = False
    relaxDamage: float | int = 1.0
    damageMax: float | int = 0.99
    temperatureFragmentationThreshold: float | int = 1500.0
    equivalentStrainRateThreshold: bool = False
    strainRateThreshold: float | int = 0.1

@ffn_define
class SmearedCracking(Damage):
    """
    Fixed smeared crack model with up to three orthogonal cracks per cell.

    The first crack opens normal to the maximum principal stress once it
    exceeds the cracking stress. This sets the crack frame (the principal
    directions), in which the second and third cracks can open later when the
    normal stress on their plane reaches the cracking stress. Cracks are stored
    as an inelastic crack strain, removed from the elastic strain like creep
    strain, so creep and other laws see the cracked stress. The crack frame can
    change during the outer iterations of a time step and is fixed from the
    next time step on.

    The crack band width is the cell size along the crack normal, or the
    constant `characteristicLength` if given. No crack opens normal to a
    non-solved (empty) direction, e.g. normal to z in a 2D r-theta case.
    The cracking stress of each cell is read from the `crackingStress` field
    if present in the start time folder, else uniform or sampled from a
    Weibull distribution.

    For 2D r-theta and 3D meshes. On axisymmetric (wedge) meshes the hoop
    direction is not resolved and the run stops: use
    `smearedCrackingAxisymmetric`.

    For a crack to localise in one cell, activate `multiMaterialCorrection`
    (type `uniform`, weight 1) in `mechanicsSolverOptions`: the face
    displacements then account for the crack strain jump between cells.
    Without it the cell strains are smoothed over the neighbours and the crack
    spreads over several cells.

    Written fields: `crackStrain` (global frame), `crackFrame` (rows are the
    crack normals), `crackStrainLocal` and `crackStrainMax` (one component per
    crack plane), `nCrackPlanes` and `crackingStress`.


    Options
    -------
    crackingStress : scalar
        Tensile stress at which a crack opens [Pa]; mean value if
        `weibullModulus` is set. Not used if the `crackingStress` field is
        read from the start time folder.
        (required: True)

    fractureEnergy : scalar
        Fracture energy per unit crack area [J/m2].
        (required: True)

    characteristicLength : scalar
        Constant crack band width [m]. 0 (default) uses the cell width along
        the crack normal.
        (default: 0; required: False)

    softening : word
        Softening law of the normal stress across a crack: ``linear``,
        ``exponential`` or ``abrupt``.
        (default: 'linear'; required: False)

    snapBack : word
        Action if the crack band is too wide for the softening law: ``fatal``
        (stop and give the largest allowed width), ``reduceStrength`` (lower
        the cracking stress of that crack plane) or ``abrupt`` (that crack
        plane drops its stress to zero at the cracking stress; the other
        planes keep their softening law). `smearedCrackingAxisymmetric` uses
        ``abrupt`` when the keyword is absent.
        (default: 'fatal'; required: False)

    weibullModulus : scalar
        Weibull modulus $m$ of the cracking stress; 0 gives a uniform cracking
        stress.
        (default: 0.0; required: False)

    weibullReferenceVolume : scalar
        Reference volume $V_0$ of the Weibull size effect [m3]; 0 gives no
        size effect.
        (default: 0.0; required: False)

    seed : label
        Seed of the Weibull sampling.
        (default: 0; required: False)

    shearRetention : scalar
        Shear retention factor beta in (0, 1]: shear stress on a cracked plane
        relative to the uncracked shear stress. 1 keeps full shear transfer.
        (default: 1.0; required: False)

    convergenceTolerance : scalar
        Outer-loop convergence tolerance on the maximum change of the crack
        strain tensor between two rheology updates.
        (default: 1e-06; required: False)

    crackInitiation : word
        When a cell that has never cracked may start cracking. iteration: in
        any inner iteration in which its stress exceeds the cracking stress.
        timeStep: only in the time step after a converged time step that ended
        above the cracking stress; the crack then starts from a converged
        stress field, and the crack pattern does not depend on the solver
        iterations. Use timeStep with adjustTimeStep and initiationDeltaT.
        (default: 'iteration'; required: False)

    initiationDeltaT : scalar
        Largest time step [s] after a time step that found new cracks
        (crackInitiation timeStep, adjustTimeStep on); the default sets no
        limit.
        (default: 1.0e15; required: False)

    maxOverstress : scalar
        Largest stress above the cracking stress, as a fraction of it, that an
        uncracked cell is predicted to reach in a time step; the time step is
        limited from the growth of the largest stress-to-strength ratio in the
        previous time step (crackInitiation timeStep, adjustTimeStep on).
        (default: 0.01; required: False)

    maxSofteningIncrement : scalar
        Largest drop of the normal stress of a crack along the softening law
        in a time step, as a fraction of the cracking stress; the next time
        step is scaled to it (adjustTimeStep on). Cracks that open fully are
        not counted.
        (default: 0.2; required: False)
    """
    TYPE: ClassVar[str] = 'smearedCracking'
    crackingStress: float | int
    fractureEnergy: float | int
    characteristicLength: float | int | None = None
    softening: str = 'linear'
    snapBack: str | None = None
    weibullModulus: float | int = 0.0
    weibullReferenceVolume: float | int = 0.0
    seed: int = 0
    shearRetention: float | int = 1.0
    convergenceTolerance: float | int = 1e-06
    crackInitiation: str = 'iteration'
    initiationDeltaT: float | int = 1e15
    maxOverstress: float | int = 0.01
    maxSofteningIncrement: float | int = 0.2

@ffn_define
class SmearedCrackingAxisymmetric(SmearedCracking):
    """
    Smeared crack model for axisymmetric meshes (1D wedge, 1.5D, r-z), where
    the hoop direction is not resolved. It extends `smearedCracking`; all its
    options apply.

    Three crack types are distinguished by their normal:

    - radial cracks (normal along the hoop direction): $N$ cracks share the
    circumference, so they are smeared with band width 2 pi r/N, r
    being the distance from the pin axis (through the origin along
    `pinDirection`). This band is far beyond the snap-back limit, so by
    default (keyword `snapBack` absent, unlike `fatal` in `smearedCracking`) they
    open abruptly at the cracking stress (`snapBack abrupt`);
    - circumferential cracks (normal in the r-z plane, closer to r);
    - transverse cracks (normal in the r-z plane, closer to the pin axis).

    Circumferential and transverse cracks follow the principal directions in
    the r-z plane and use the band width of `smearedCracking` (cell size or
    `characteristicLength`). Each crack type can be switched off. Transverse
    cracks are off by default when the mesh is empty along the pin axis (1D,
    1.5D) and cannot be switched on there.

    The run stops if the mesh has no wedge patch: on 2D r-theta and 3D meshes
    the cracks localise, use `smearedCracking`.

    Options (inherited)
    -------------------
    crackingStress : scalar
        Tensile stress at which a crack opens [Pa]; mean value if
        `weibullModulus` is set. Not used if the `crackingStress` field is
        read from the start time folder.
        (required: True)

    fractureEnergy : scalar
        Fracture energy per unit crack area [J/m2].
        (required: True)

    characteristicLength : scalar
        Constant crack band width [m]. 0 (default) uses the cell width along
        the crack normal.
        (default: 0; required: False)

    softening : word
        Softening law of the normal stress across a crack: ``linear``,
        ``exponential`` or ``abrupt``.
        (default: 'linear'; required: False)

    snapBack : word
        Action if the crack band is too wide for the softening law: ``fatal``
        (stop and give the largest allowed width), ``reduceStrength`` (lower
        the cracking stress of that crack plane) or ``abrupt`` (that crack
        plane drops its stress to zero at the cracking stress; the other
        planes keep their softening law). `smearedCrackingAxisymmetric` uses
        ``abrupt`` when the keyword is absent.
        (default: 'fatal'; required: False)

    weibullModulus : scalar
        Weibull modulus $m$ of the cracking stress; 0 gives a uniform cracking
        stress.
        (default: 0.0; required: False)

    weibullReferenceVolume : scalar
        Reference volume $V_0$ of the Weibull size effect [m3]; 0 gives no
        size effect.
        (default: 0.0; required: False)

    seed : label
        Seed of the Weibull sampling.
        (default: 0; required: False)

    shearRetention : scalar
        Shear retention factor beta in (0, 1]: shear stress on a cracked plane
        relative to the uncracked shear stress. 1 keeps full shear transfer.
        (default: 1.0; required: False)

    convergenceTolerance : scalar
        Outer-loop convergence tolerance on the maximum change of the crack
        strain tensor between two rheology updates.
        (default: 1e-06; required: False)

    crackInitiation : word
        When a cell that has never cracked may start cracking. iteration: in
        any inner iteration in which its stress exceeds the cracking stress.
        timeStep: only in the time step after a converged time step that ended
        above the cracking stress; the crack then starts from a converged
        stress field, and the crack pattern does not depend on the solver
        iterations. Use timeStep with adjustTimeStep and initiationDeltaT.
        (default: 'iteration'; required: False)

    initiationDeltaT : scalar
        Largest time step [s] after a time step that found new cracks
        (crackInitiation timeStep, adjustTimeStep on); the default sets no
        limit.
        (default: 1.0e15; required: False)

    maxOverstress : scalar
        Largest stress above the cracking stress, as a fraction of it, that an
        uncracked cell is predicted to reach in a time step; the time step is
        limited from the growth of the largest stress-to-strength ratio in the
        previous time step (crackInitiation timeStep, adjustTimeStep on).
        (default: 0.01; required: False)

    maxSofteningIncrement : scalar
        Largest drop of the normal stress of a crack along the softening law
        in a time step, as a fraction of the cracking stress; the next time
        step is scaled to it (adjustTimeStep on). Cracks that open fully are
        not counted.
        (default: 0.2; required: False)

    Options
    -------
    nRadialCracks : label
        Number of radial cracks $N$; required unless ``radialCracks off``.
        (required: False)

    radialCracks : bool
        Allow radial cracks (normal along the hoop direction).
        (default: True; required: False)

    circumferentialCracks : bool
        Allow circumferential cracks (normal in the r-z plane, closer to r).
        (default: True; required: False)

    transverseCracks : bool
        Allow transverse cracks (normal in the r-z plane, closer to the pin
        axis). Default on if the axial direction is solved (r-z), off
        otherwise (1D, 1.5D).
        (required: False)
    """
    TYPE: ClassVar[str] = 'smearedCrackingAxisymmetric'
    nRadialCracks: int | None = None
    radialCracks: bool = True
    circumferentialCracks: bool = True
    transverseCracks: bool | None = None
