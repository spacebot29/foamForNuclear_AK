.. _caseFolderStructureGF:


Case Folder
===========

The folder structure of a GeN-Foam case is similar to that of typical
multi-region solvers shipped with OpenFOAM (e.g., ``chtMultiRegionFoam``).
While more traditional OpenFOAM solvers (e.g., ``pimpleFoam`` or
``simpleFoam``) only have the ``0/``, ``constant``, and ``system`` folders,
in GeN-Foam, each of these folders is further subdivided into subfolders, one
for every region being solved. In the example below, the user is making use
of one fluid region, two solid regions, and one neutronics region. In GeN-Foam,
each region is always associated with a single module. For multi-physics
simulations involving multiple modules in the same region of space (e.g.,
porous-medium thermal hydraulics and diffusion neutronics in a reactor core),
the user must employ multiple overlapping meshes coupled through mesh-to-mesh
projection.

.. code-block:: text

    case/
    │
    ├── 0/                              # Initial conditions for all regions
    │   ├── fluidRegion/                # Fluid region fields
    │   │   ├── T                       # Temperature
    │   │   ├── U                       # Velocity
    │   │   └── p_rgh                   # Pressure
    │   ├── solidRegion1/               # Solid region 1 fields
    │   │   ├── T
    │   │   └── D                       # Displacement
    │   ├── solidRegion2/
    │   │   └── T
    │   └── neutronicsRegion/           # Neutronics region fields
    │       └── defaultFlux             # Neutron flux
    │
    ├── constant/
    │   ├── fluidRegion/
    │   │   ├── polyMesh/
    │   │   └── g
    │   │   └── phaseProperties
    │   │   └── thermophysicalProperties
    │   │   └── turbulenceProperties
    │   ├── solidRegion1/
    │   │   ├── polyMesh/
    │   │   └── thermoMechanicalProperties
    │   ├── solidRegion2/
    │   │   ├── polyMesh/
    │   │   └── thermoMechanicalProperties
    │   ├── neutronicsRegion/
    │   │   ├── polyMesh/
    │   │   ├── nuclearData           # Nuclear cross-section data
    │   │   └── neutronicsProperties    # Solver-specific neutronics settings
    │   └── regionProperties            # Lists all regions
    │
    ├── system/
    │   ├── fluidRegion/
    │   │   ├── fvSchemes
    │   │   └── fvSolution
    │   ├── solidRegion1/
    │   │   ├── fvSchemes
    │   │   └── fvSolution
    │   ├── solidRegion2/
    │   │   ├── fvSchemes
    │   │   └── fvSolution
    │   ├── neutronicsRegion/
    │   │   ├── fvSchemes
    │   │   └── fvSolution
    │   ├── decomposeParDict            # For parallel runs
    │   ├── regionsDict                 # Coupling control
    │   └── controlDict                 # Solution control
    │
    ├── postProcessing/
    │
    ├── Allrun
    └── Allclean


.. note ::

    Region names are arbitrary. The ``regionsDict`` dictionary defines which
    physics is solved within each region (see
    :ref:`Coupled Solutions <couplingGF>`).

.. note ::

    The fields within each ``0/`` and ``constant/`` subfolder depend entirely
    on the physics that the user chooses to solve in that region. Often, only
    some fields are mandatory. See the user guide for the
    :ref:`Physics Modules <modules>` for more details.

.. note ::

    Regions in a multi-region case can be:

    - **Adjacent**, exchanging data through shared boundaries.
    - **Overlapping**, coupled through mesh-to-mesh projection methods.
    - **Independent**, with no direct interaction.

    Any combination of these configurations is supported, enabling flexible
    multi-physics coupling.


Folder Overview
---------------

At the start of a simulation, a GeN-Foam case must contain the following three
folders, each with subfolders for the individual regions:

1. **0/ (or different starting-time folder)**
   Contains the initial and boundary conditions for all fields in all regions.

2. **constant/**
   Contains mesh information (within ``polyMesh/``), material properties,
   behavioral models and correlations, and module-specific settings.

3. **system/**
   Contains control and numerical settings for the simulation, including
   discretization schemes (``fvSchemes``), linear solvers (``fvSolution``),
   and the main simulation controls (``regionsDict`` and ``controlDict``).
   Other files that may be present in this folder include ``blockMeshDict``,
   the input dictionary for the ``blockMesh`` utility used for mesh generation,
   and ``changeDictionaryDict``, which contains instructions for modifying
   patch boundaries or other dictionaries through the ``changeDictionary``
   utility.

After the simulation is performed, additional folders and files may appear,
depending on the settings configured by the user:

- **Time folders**: Generated during the simulation, these folders store field
  values for specific time steps (e.g., ``0.5/``, ``1.0/``).
- **postProcessing/ folder**: Contains data from post-processing operations
  performed during or after the simulation, provided that the user has set up
  at least one ``functionObject``.

.. note::

   The initial folder can also differ from ``0/``. In that case, ensure that
   either ``fromLatestTime`` is selected as ``startFrom`` in the *controlDict*,
   or that ``startTime`` is set appropriately and ``startFrom`` is configured
   to ``startTime``.



Optional Files
--------------

A GeN-Foam case may also include optional files, such as:

- **Allrun and Allclean scripts**: Bash scripts for running and cleaning cases.
- **Residuals.gp or similar**: Gnuplot scripts for visualizing simulation
  residuals.
- **plot.py or similar**: Python scripts for plotting data from the
  ``postProcessing/`` folder.

.. note::

   The ``Allrun`` and ``Allclean`` scripts, as well as plotting scripts, are
   not directly part of OpenFOAM and are not necessary to run a GeN-Foam
   simulation successfully. They simply group together the shell commands
   needed to execute the case.