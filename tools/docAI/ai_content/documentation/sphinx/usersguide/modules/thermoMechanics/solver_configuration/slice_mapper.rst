Axial slice mapper
==================

The ``sliceMapper`` model defines axial slices that enable one-dimensional,
slice-based operations on a three-dimensional mesh in the thermo-mechanics
module (the OFFBEAT/GeN-Foam solid region).

Although OFFBEAT supports arbitrary geometries and unstructured meshes,
some behavioural models used in fuel performance originate from traditional
1.5-D approaches. These models may require quantities averaged over axial
slices, such as burnup or heat source density.

For example:

* certain relocation correlations;
* the ``Lassmann`` burnup model; and
* axial force balance when using the ``modifiedPlaneStrain`` option in
  ``rheologyOptions``.

In these situations, slice-averaged quantities must be computed in a way
that remains compatible with traditional fuel-performance approaches.

However, OpenFOAM does not natively provide a concept of axial slices, and
such a concept cannot be directly generalized to arbitrary three-dimensional
domains. The ``sliceMapper`` class addresses this limitation by defining a
mapping between the three-dimensional mesh cells and a set of virtual
one-dimensional axial slices.

-------------------------------------------------------------------------------

.. rubric:: Selection in ``solverDict``

The axial slice mapper is selected in ``solverDict`` through the
``sliceMapper`` dictionary, located in ``constant/`` for OFFBEAT or in
``constant/<regionName>/`` for GeN-Foam:

.. code-block:: cpp

   sliceMapper
   {
       type byMaterial;
       // additional options (if any)
   }

If the ``sliceMapper`` dictionary is not present in ``solverDict``, no slice
mapping is created. Consequently, some models that rely on slice-averaged
quantities may not function correctly.

-------------------------------------------------------------------------------

.. warning::

   Axial slices are **not physical subdivisions of the mesh**.

   Instead, the ``sliceMapper`` constructs a *virtual mapping* by storing
   the indices of the cells belonging to each slice. Other models can then
   perform slice-based operations using this mapping as though the slices
   were explicitly present in the geometry.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following slice mapper
models:

.. toctree::
   :maxdepth: 1
   :caption: Slice mapper models
   :glob:

   ../../../../../cppapi/generated/offbeatLib/sliceMapper/*