.. _userguide_thermalhydraulics_subsolvers:

Sub-solvers
-----------

Thermal-hydraulics calculations are performed by classes derived from
:ref:`thermalHydraulicsModel.H <thermalHydraulicsModel>`. These classes contain
specific sub-solvers. For users, the derived classes correspond to
runtime-selectable models. The sub-solver used in a simulation is normally
selected at the application level where the modules are used. In GeN-Foam, for
example, the module is selected in ``regionsDict`` (see
:ref:`Achieving coupled solutions <couplingGF>`). Available sub-solvers
include:

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../cppapi/generated/modules/thermalHydraulics/**

.. raw:: html

   <br><br>

.. See refs:
    :ref:`RADMAN2021111178 <RADMAN2021111178>`
    :ref:`RADMAN2021111422 <RADMAN2021111422>`