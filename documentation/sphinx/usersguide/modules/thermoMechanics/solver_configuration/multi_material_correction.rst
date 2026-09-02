Multi-material interface
========================

The ``multiMaterialInterface`` correction was originally developed to enable
the treatment of multi-material bodies with perfectly bonded interfaces (i.e.,
no external patch separating different ``cellZones``) in OFFBEAT.

This treatment is inspired by the original work of Tukovic et al.
:cite:`TukovicMultiMaterial` (as well as of the implicit contact boundary
condition developed by Scolaro et al. :cite:`ScolaroImplicitContact`), extending
their approach within the mesh.

It has been observed that the ``multiMaterialInterface`` correction also enhances
accuracy in single-material domains, particularly in cases with significant
temperature gradients, variable material properties, or additional strain
components such as creep. Indeed, when force conservation is applied fully between
adjacent cells with such non-uniformities, it results in the derivation of a
different stress discretization (both for the implicit and explicit component) as
well as of a different internal face displacement interpolation (thus a different
gradient scheme). **This correction is not activated by default, but it is
recommended to activate it in most cases, if convergence permits.**

In brief, without delving into the mathematical details, the
``multiMaterialCorrection``, when used in a ``mechanicsSubSolver``, employs
custom gradient and Laplacian schemes that enforce full conservation at cell
interfaces. **Consequently, the schemes indicated in** ``fvSchemes`` **for the
gradient and Laplacian for the displacement fields are disregarded in favor of
this corrected approach.**

The ``multiMaterialInterface`` correction is activated automatically when the
``multiMaterialCorrection`` dictionary is defined in the ``mechanicsOptions``
dictionary, which in turn is located within the ``solverDict``. The type of
``multiMaterialInterface`` class must then be selected with the ``type`` keyword.

-------------------------------------------------------------------------------

.. warning::

   Although the reasons are not entirely understood, it has been found that
   applying the full multi-material correction for every internal face may
   negatively impact convergence. For this reason, the ``multiMaterialInterface``
   classes use a system of weights to allow for partial use of the correction.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following multi-material
interface models:

.. toctree::
   :maxdepth: 1
   :caption: Multi-material interface models
   :glob:

   ../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/*
