.. _userguide_neutronics_crmove:

The *CRmove* dictionary
=======================

``constant/<region>/CRmove`` moves control rods during a run of a spatial
solver (diffusion, SP3, SN, adjoint). It is optional. The file name is
``CRmove``, with a lower-case *m*: a file named ``CRMove`` is ignored without a
message on case-sensitive file systems. Point kinetics does not read it (its
control-rod reactivity comes from the ``reactivityMap`` of a
``drivelineFeedback`` term, ``controlRodReactivityMap`` with the flat
keywords, see :ref:`userguide_neutronics_pointKinetics`).

-------------------------------------------------------------------------------

Model
-----

A control rod is a cellZone of the mesh, with a second cellZone, the follower,
below it: the follower is the material that takes the place of the rod when
the rod moves. The rods move along :math:`\mathbf{n}`, the unit vector of
``axialOrientation`` (*neutronicsProperties*, default (0 0 1)); heights are
:math:`h = \mathbf{C}\cdot\mathbf{n}` for a cell centre :math:`\mathbf{C}`.
The boundary between rod and follower is at the height

.. math::

   h_\mathrm{tip}(t) = h_\mathrm{f,max} - d_0
                     - v\,\big(\min(\max(t, t_s), t_e) - t_s\big)

where :math:`h_\mathrm{f,max}` is the largest height of the cell centres of the
follower zone, :math:`d_0` = ``initialDistanceFromMeshCR``, :math:`v` =
``speed``, :math:`t_s` = ``startTime`` and :math:`t_e` = ``endTime``. Cells of
the follower zone above :math:`h_\mathrm{tip}` take every quantity of the rod
zone (cross-sections, ``IV``, ``Beta``, ``lambda``, the fractions and the
discontinuity factor, also the scattering built with ``isLowMemory``), and
cells of the rod zone below :math:`h_\mathrm{tip}` take those of the follower
zone. A positive speed (or a positive :math:`d_0`) moves the tip towards
:math:`-\mathbf{n}`, which inserts a rod that enters the core from the side
:math:`\mathbf{n}` points to. The cross-sections of both zones are
interpolated with the coupling fields as for any zone. ``adjustDiscFactors``
is not supported with moving rods (the adjustment integrates each zone over
its own cells). With ``isReadXS true``
the cross-section fields read keep their values in the cells of both zones
(see :ref:`userguide_neutronics_nuclearData`), while ``IV``, ``Beta``,
``lambda``, the fractions and the discontinuity factor still follow the tip:
the follower cells above the tip and the rod cells below it then combine the
cross-sections read with these data of the other zone.

-------------------------------------------------------------------------------

Keywords
--------

.. code-block:: cpp

   zones
   (
       controlRod1                     // cellZone of the rod
       {
           startTime                   1001;       // s
           endTime                     1003;       // s
           speed                       0.5;        // m/s, positive towards -n
           initialDistanceFromMeshCR   0.0;        // m, positive towards -n
           followerName                follower1;  // cellZone of the follower
       }
       controlRod2
       {
           ...
       }
   );

.. list-table::
   :widths: 30 12 12 46
   :header-rows: 1

   * - Keyword
     - Default
     - Unit
     - Meaning
   * - ``startTime``
     - 0
     - s
     - start of the motion
   * - ``endTime``
     - 0
     - s
     - end of the motion, not earlier than ``startTime``
   * - ``speed``
     - 0
     - m/s
     - speed of the tip, positive towards :math:`-\mathbf{n}`
   * - ``initialDistanceFromMeshCR``
     - 0
     - m
     - initial offset of the tip from its position in the mesh, positive
       towards :math:`-\mathbf{n}`
   * - ``followerName``
     - required
     - \-
     - cellZone of the follower

The name of each entry and its ``followerName`` must be cellZones of the
neutronics mesh and zones of the reference state of *nuclearData* (the rod
zone may be absent from the mesh for a rod withdrawn from it). A rod name
that is not a zone of *nuclearData*, a ``followerName`` that is not a cellZone
or has no cells, and an ``endTime`` earlier than ``startTime`` (``endTime``
defaults to 0, so a rod that starts later needs one), stop the run at start-up
with an error naming *CRmove*. The log
prints ``Number of control rods: <n>`` at start-up and
``Control rod <name> in position: <h>`` at each call.

An example is in the tutorial ``reactorCases/3D_SmallESFR``
(``constant/neutroRegion/CRmove``); the case itself does not move the rods.
