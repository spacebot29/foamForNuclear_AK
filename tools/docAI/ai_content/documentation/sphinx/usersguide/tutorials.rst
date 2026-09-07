.. _usersguide_tutorials:

--------------------------
Tutorials and Verification
--------------------------

FFN is distributed with a collection of **tutorials** and **verification cases**
covering GeN-Foam, OFFBEAT, and FMI physics. Most of these cases are also part
of the :ref:`regression test suite <regression>`.

Each case normally includes:

- a ``README.md`` file describing the case;
- commented input dictionaries that help identify the purpose of non-obvious
  parameters;
- an ``Allrun`` script, whose steps also illustrate how to set up new
  simulations;
- an ``Allrun_parallel`` script for computationally intensive cases; and
- an ``Allclean`` script for complex cases, which resets the case before it is
  re-run.

The documentation is organised into the following sections:

.. toctree::
   :maxdepth: 3
   :numbered:

   tutorials/tutorials
   tutorials/verification
   tutorials/regression