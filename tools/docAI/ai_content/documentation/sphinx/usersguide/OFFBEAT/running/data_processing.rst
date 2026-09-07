Post-processing
===============

.. warning::

   This page is a work in progress.

-------------------------------------------------------------------------------

Graphical visualisation using ParaView
--------------------------------------

Several tutorials explain how to use ParaView to visualise CFD
simulation results. This guide assumes that the reader is already
familiar with ParaView and with post-processing OpenFOAM simulations.

A fairly comprehensive overview is provided in the
`OpenFOAM User Guide <https://cfd.direct/openfoam/user-guide/v9-paraview/>`_.

The recommended approach for visualising solution fields from
OFFBEAT simulations is to use ``paraFoam``, the ParaView plugin
shipped with OpenFOAM. Although ParaView includes its own built-in
OpenFOAM reader, ``paraFoam`` generally provides better support for
cases containing ``cellZones``. OFFBEAT uses ``cellZones`` to define
different material regions in the mesh.

Using ``paraFoam`` makes it possible to focus on specific materials,
such as fuel or cladding, and to visualise quantities such as gap width
or fuel-cladding contact pressure.

Launch ParaView from the command line as follows:

.. code-block:: bash

   paraFoam -case <case_directory>

In some cases, ``paraFoam`` may not be available, for example, when
running simulations on a computing cluster. In that case, use
ParaView's built-in OpenFOAM reader:

* create an empty file named ``.foam`` in the case folder;
* open this file directly in ParaView.

-------------------------------------------------------------------------------

List of fields
--------------

The list of fields available for visualisation in ParaView is extensive.
The following sections provide a brief overview.

Basic solution fields
^^^^^^^^^^^^^^^^^^^^^

* displacement vector ``D`` [m]
* temperature ``T`` [K]

Strain
^^^^^^

* total strain tensor ``epsilon`` [-]
* creep strain ``epsilonCreep`` [-]
* additional strain components, depending on the model

Stress
^^^^^^

* stress tensor ``sigma`` [Pa]
* von Mises stress ``sigmaEq`` [Pa]
* hydrostatic stress ``sigmaHyd`` [Pa]
* yield stress ``sigmaY`` [Pa]

Other quantities
^^^^^^^^^^^^^^^^

* burnup ``BU`` [MWd/MTU]
* fast fluence ``fastFluence``

Gap-related quantities
^^^^^^^^^^^^^^^^^^^^^^

* gap width ``gapWidth`` [m]
* gap contact pressure ``interfaceP`` [Pa]

These quantities are typically non-zero only on the boundaries of the
gap.

-------------------------------------------------------------------------------

TUBRNP-related fields
---------------------

Examples include:

* isotope concentrations, such as ``N_Am241`` and ``N_Pu240``
* burnup in MWd/kgU (``BUkgU``)
* radial form factor (``formFactorTUBRNP``)

-------------------------------------------------------------------------------

SCIANTIX-related fields
-----------------------

Examples include:

* ``Grain_radius``
* ``Gas_produced``
* ``Gas_grain``
* ``Gas_grain_solution``
* ``Gas_grain_bubbles``
* ``Gas_boundary``
* ``Gas_released``
* ``Effective_burn_up``
* ``Oxygen_to_metal_ratio``
* ``Helium_produced``
* ``Helium_grain``
* ``Helium_grain_solution``
* ``Helium_grain_bubbles``
* ``Helium_boundary``
* ``Helium_released``
* ``Intragranular_bubble_concentration``
* ``Intragranular_bubble_radius``
* ``Intragranular_gas_swelling`` (tensor)
* ``Intergranular_bubble_concentration``
* ``Intergranular_atoms_per_bubble``
* ``Intergranular_vacancies_per_bubble``
* ``Intergranular_bubble_radius``
* ``Intergranular_bubble_area``
* ``Intergranular_bubble_volume``
* ``Intergranular_fractional_coverage``
* ``Intergranular_saturation_fractional_coverage``
* ``Intergranular_gas_swelling`` (tensor)
* ``Intergranular_fractional_intactness``

-------------------------------------------------------------------------------

Tips and tricks for graphical post-processing
---------------------------------------------

Dealing with the high aspect ratio of fuel rod models
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Fuel rod models typically have a very high aspect ratio
(height ≫ radius). Consequently, results can appear as extremely thin
vertical structures in ParaView, making radial behaviour difficult to
visualise.

In such cases, use the **Transform** filter to scale the z-direction.

For typical LWR fuel rods with approximately

.. math::

   \frac{R}{H} \approx 10^{-3}

a scaling of approximately

.. math::

   z \approx 5 \times 10^{-3}

generally provides a good visualisation.

Disable the **Transform all Input Vectors** option so that vector and
tensor fields are not distorted.

To visualise displacement and gap closure, apply the **Warp By Vector**
filter using the displacement field ``D`` (or ``DD``).

* warp factor = 1 → realistic deformation;
* larger factors → enhanced visualisation of deformation.

Apply this filter **before** the Transform filter to avoid unrealistic
distortion in the axial direction.

-------------------------------------------------------------------------------

Saving ParaView states
----------------------

ParaView state files can be used to save the complete configuration of
a visualisation pipeline.

This avoids having to reopen the case and recreate the filters each time
ParaView is launched.

See the ParaView documentation:

https://www.paraview.org/Wiki/Advanced_State_Management#Save_State_/_Load_State

-------------------------------------------------------------------------------

Post-processing using OpenFOAM utilities
----------------------------------------

Graphical visualisation with ParaView is useful for qualitative
analysis, but quantitative analysis is usually performed using OpenFOAM
sampling utilities.

Descriptions of these utilities are available in the OpenFOAM User
Guide:

* https://cfd.direct/openfoam/user-guide/v9-post-processing-cli
* https://cfd.direct/openfoam/user-guide/v9-graphs-monitoring

Two utilities are particularly relevant to fuel behaviour applications.

-------------------------------------------------------------------------------

Probing data
------------

Probes can be defined in ``controlDict`` to extract time-dependent
values at specific mesh locations.

They are useful in validation exercises for which experimental
measurements, such as thermocouple data, are available.

For example, the following configuration probes centreline temperature
and burnup at three axial locations.

``system/probes``

.. code-block:: c

   points
   (
       (0.0 0.0 1.0)
       (0.0 0.0 1.5)
       (0.0 0.0 2.0)
   );

   fields (T BU);

   #includeEtc "caseDicts/postProcessing/probes/probes.cfg"

``system/controlDict``

.. code-block:: c

   functions
   {
       #includeFunc probes
   }

During the simulation, OFFBEAT writes ASCII tables to

``postProcessing/probes/<time>/``

These files can be plotted using any external tool.

-------------------------------------------------------------------------------

Line graphs
-----------

Radial and axial profiles, such as temperature ``T``, can be extracted
using OpenFOAM sampling tools.

For example, the following configuration can be saved in
``system/sampleLines``:

.. code-block:: c

   type                sets;
   interpolationScheme cellPointFace;
   setFormat           csv;
   libs                ("libsampling.so");

   sets
   (
       radialProfile
       {
           type    lineCellFace;
           axis    distance;
           start   (0 0 1.6);
           end     (5.6e-3 0 1.6);
       }

       axialProfile
       {
           type    lineCellFace;
           axis    distance;
           start   (0 0 0);
           end     (0 0 3.2);
       }
   );

   fields (T);

After the simulation finishes, run:

.. code-block:: bash

   postProcess -func sampleLines

This generates CSV files in

``postProcessing/sampleLines/<time>/``

The files can be plotted using standard graphing tools.