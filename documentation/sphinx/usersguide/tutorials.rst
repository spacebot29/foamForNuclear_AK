.. _usersguide_tutorials:

--------------------------
Tutorials and Verification
--------------------------

FFN is distributed with a collection of **tutorials** and **verification cases**
covering GeN-Foam, OFFBEAT, and FMI physics.
Most of these cases are also part of the :ref:`regression test suite <regression>`.

Each case normally includes:

- a ``README.md`` file describing the case
- commented input dictionaries to help identify the role of non-obvious parameters
- an ``Allrun`` script; its steps also illustrate how to set up new simulations
- (computationally intensive cases) an ``Allrun_parallel`` script
- (complex cases) an ``Allclean`` script to reset the case before re-running

The documentation is organised into the following sections:

.. toctree::
   :maxdepth: 3
   :numbered:

   tutorials/tutorials
   tutorials/verification
   tutorials/regression


