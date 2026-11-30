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
the rod moves. The rods move along the global z axis, whatever
``axialOrientation``. The boundary between rod and follower is at the height

.. math::

   z_\mathrm{tip}(t) = z_\mathrm{f,max} - d_0
                     - v\,\big(\min(\max(t, t_s), t_e) - t_s\big)

where :math:`z_\mathrm{f,max}` is the largest z of the cell centres of the
follower zone, :math:`d_0` = ``initialDistanceFromMeshCR``, :math:`v` =
``speed``, :math:`t_s` = ``startTime`` and :math:`t_e` = ``endTime``. Cells of
the follower zone above :math:`z_\mathrm{tip}` take the cross-sections of the
rod zone, and cells of the rod zone below :math:`z_\mathrm{tip}` take those of
the follower zone. A positive speed (or a positive :math:`d_0`) moves the tip
towards -z, which inserts a rod that enters the core from above. The
cross-sections of both zones are interpolated with the coupling fields as for
any zone.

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
           speed                       0.5;        // m/s, positive towards -z
           initialDistanceFromMeshCR   0.0;        // m, positive towards -z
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
     - end of the motion
   * - ``speed``
     - 0
     - m/s
     - speed of the tip, positive towards -z
   * - ``initialDistanceFromMeshCR``
     - 0
     - m
     - initial offset of the tip from its position in the mesh, positive
       towards -z
   * - ``followerName``
     - required
     - \-
     - cellZone of the follower

The name of each entry and its ``followerName`` must be cellZones of the
neutronics mesh and zones of the reference state of *nuclearData*. The log
prints ``Number of control rods: <n>`` at start-up and
``Control rod <name> in position: <z>`` at each call.

.. note::

   Known defect: a ``followerName`` that is not a cellZone gives only the
   warning ``Control rod with follower: <name> does not exists``; the solver
   then reads invalid memory, which stops the run or gives a wrong position.

An example is in the tutorial ``reactorCases/3D_SmallESFR``
(``constant/neutroRegion/CRmove``); the case itself does not move the rods.
