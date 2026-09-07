Multi-material interface
========================

The ``multiMaterialInterface`` correction was originally developed to enable
the treatment of multi-material bodies with perfectly bonded interfaces (i.e.,
without an external patch separating different ``cellZones``) in OFFBEAT.

This treatment is inspired by the original work of Tukovic et al.
:cite:`TukovicMultiMaterial`, as well as by the implicit contact boundary
condition developed by Scolaro et al. :cite:`ScolaroImplicitContact`. It extends
their approach within the mesh.

It has been observed that the ``multiMaterialInterface`` correction also
improves accuracy in single-material domains, particularly in cases with
significant temperature gradients, variable material properties, or additional
strain components such as creep. When force conservation is fully enforced
between adjacent cells with such non-uniformities, it leads to a different
stress discretization for both the implicit and explicit components. It also
results in a different interpolation of the displacement at internal faces and,
therefore, a different gradient scheme. **This correction is not activated by
default, but it is recommended for most cases if convergence permits.**

In brief, without delving into the mathematical details, the
``multiMaterialCorrection``, when used in a ``mechanicsSubSolver``, employs
custom gradient and Laplacian schemes that enforce full conservation at cell
interfaces. **Consequently, the gradient and Laplacian schemes specified in**
``fvSchemes`` **for the displacement fields are disregarded in favor of this
corrected approach.**

The ``multiMaterialInterface`` correction is activated automatically when the
``multiMaterialCorrection`` dictionary is defined in the ``mechanicsOptions``
dictionary, which is located within the ``solverDict``. The type of
``multiMaterialInterface`` class must then be selected using the ``type``
keyword.

-------------------------------------------------------------------------------

.. warning::

   Although the reasons are not fully understood, applying the complete
   multi-material correction to every internal face has been found to
   negatively impact convergence. For this reason, the
   ``multiMaterialInterface`` classes use a system of weights that allows
   partial application of the correction.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following multi-material
interface models:

.. toctree::
   :maxdepth: 1
   :caption: Multi-material interface models
   :glob:

   ../../../../../cppapi/generated/offbeatLib/physicsSubSolvers/mechanicsSubSolver/multiMaterialInterface/*