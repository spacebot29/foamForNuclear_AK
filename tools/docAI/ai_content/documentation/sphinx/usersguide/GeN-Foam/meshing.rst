.. _meshingGF:


Meshing
=======

Meshing is a fundamental step in setting up any OpenFOAM-based simulation,
including multiphysics cases in foamForNuclear. This section introduces
general concepts, region-specific requirements, and workflows for external
meshing tools.


General Concepts
----------------

OpenFOAM uses **polyhedral meshes**, which are stored in the
``constant/polyMesh`` folder of each region. A mesh consists of points,
faces, and cells that are organized to support finite-volume discretization.

Meshes can be generated using:

- **OpenFOAM utilities**, such as ``blockMesh`` for structured meshes and
  ``snappyHexMesh`` for unstructured meshes.
- **External tools**, such as Salome, Gmsh, Cubit, and various ANSYS tools.
- **Conversion utilities**: OpenFOAM ships with many mesh converters, such as
  ``fluentMeshToFoam``, ``gmshToFoam``, and ``cubitToFoam``, for importing
  meshes from other platforms.
- **foamForNuclear Python API utilities**: Python-oriented utilities that
  simplify the use of ``blockMesh`` (see :ref:`Meshing routine <pythonapi_mesh>`).

.. note::

    Each region in a multiregion case (e.g., fluid, solid, or neutronics)
    requires its own mesh, stored under
    ``constant/<regionName>/polyMesh``.


Cell Zones
----------

Many physics modules in foamForNuclear require **cellZones** to define
subsets of the mesh to which models are applied, such as fuel regions,
cladding, and coolant channels. A **cellZone** is a named collection of cells
within a region.

- In **Salome**, cellZones correspond to **groups of volumes** created during
  geometry partitioning.
- In **Gmsh**, they are defined as **physical volume groups**.
- In **Cubit**, zones are typically created as **block sets**.

These groups are preserved during mesh export and recognized by OpenFOAM
converters, which create entries in
``constant/<regionName>/cellZones``.


External Meshing Tools
----------------------

foamForNuclear supports meshes from both proprietary and open-source tools.
The following are example workflows:

**1. Salome Workflow**

- Create the geometry and partition it into volumes.
- Assign **groups** to each physical region, such as fuel, cladding, and
  coolant.
- Generate the mesh and export it in UNV format.
- Convert it to OpenFOAM format using ``ideasUnvToFoam``.
- Verify that the cellZones were imported correctly.

**2. Gmsh Workflow**

- Build the geometry and define **Physical Groups** for the volumes.
- Generate the mesh and export it in Gmsh format (``.msh``).
- Convert it using ``gmshToFoam``.
- Check ``constant/<regionName>/cellZones`` for the zone definitions.

.. tip::

    Always check the mesh quality using ``checkMesh`` after conversion.
    Poor-quality cells can lead to solver instability.

.. warning::

    When converting a mesh to the OpenFOAM (``polyMesh`` folder) format,
    cellSets rather than cellZones may sometimes be created. The
    ``topoSetDict`` utility can be used to convert cellSets to cellZones.


Changing Patch Type (Optional)
------------------------------

Boundary types, such as ``wedge``, ``empty``, and ``coupled``, may need to be
adjusted after mesh generation. Use:

- ``foamDictionary``: Reads ``system/changeDictionaryDict`` to modify patch
  definitions or other entries.

.. warning::

    ``foamDictionary`` has replaced ``changeDictionary``, which was used in
    older OpenFOAM versions.


Example
-------

The `3D_SmallESFR <https://gitlab.com/foamForNuclear/foamForNuclear/-/tree/master/tutorials/reactorCases/3D_SmallESFR/>`_
tutorial includes an example of mesh generation with Gmsh
`GMSH2009 <https://onlinelibrary.wiley.com/doi/10.1002/nme.2579>`_.
The folder contains the *3dESFRMesh* subfolder, which includes three
subfolders for generating the meshes for neutronics, thermal-hydraulics, and
thermal-mechanics. To create the 3D ESFR core geometry, execute the following
command in a terminal:

.. code :: bash

    gmsh esfMain.geo


This command creates the geometry, after a relatively long time, and opens the
Gmsh graphical interface. The geometry must then be meshed, and the resulting
mesh must be saved and copied to the root of the *3D_SmallESFR* folder.

In a terminal, run:

.. code :: bash

    gmshToFoam nameMeshFile


A *polyMesh* folder will be created or updated in the *constant* folder. Copy
this folder to *constant/neutroRegion*, *constant/fluidRegion*, or
*constant/thermoMechanicalRegion*, and repeat the operation for all meshes.

Please note that the *3D_SmallESFR* tutorial already contains the correct
*polyMesh* folders, so the mesh-generation step can be skipped.