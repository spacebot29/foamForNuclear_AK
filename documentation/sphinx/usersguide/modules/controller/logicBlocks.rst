.. _userguide_controller_logicblocks:


Logic Blocks
------------

Controller are built using elementary logic blocks. They can be chained to form
complex logic structures.

All control logic blocks are listed below:

.. toctree::
   :maxdepth: 1
   :glob:

   ../../../cppapi/generated/modules/controller/**


Logic blocks can be grouped into two different categories:

- SISO: Single-Input-Single-Output logic block that process a single input and
  output a single output (e.g ``gain``, ``integrator``, ...).
- MISO: Multiple-Inputs-Single-Output logic block that process multiple inputs and
  output a single output (e.g ``adder``, ``multiplier``, ...).
