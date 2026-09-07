Code Installation
=================

Requirements
------------

OFFBEAT has been developed and tested on Ubuntu and Red Hat Enterprise Linux
distributions. It should compile and run without problems on any Linux system
supported by OpenFOAM.

The code supports compilation with both the OpenFOAM Foundation version
(``.org``) and the ESI version (``.com``) of OpenFOAM. Specifically, it is
compatible with:

- `OpenFOAM-9 <https://openfoam.org/release/9>`_ from the OpenFOAM Foundation
- `OpenFOAM-v2512 <https://www.openfoam.com/news/main-news/openfoam-v2512>`_
  from the ESI Group

The OFFBEAT compilation script automatically identifies the OpenFOAM version
whose environment is currently sourced.


Installation
------------

Ensure that OpenFOAM is installed and that its environment is properly
configured for compiling OpenFOAM applications. See the
`OpenFOAM User Guide <https://cfd.direct/openfoam/user-guide/v9-compiling-applications>`_
for more information.

To clone the OFFBEAT repository and install the *master* branch, create a
directory to contain the source files. Typically, this directory is located
inside::

  OpenFOAM/userName-v2512/applications/solvers

where ``userName`` must be adapted accordingly.

Then execute the following commands:

.. code-block:: bash

   git clone https://gitlab.com/foam-for-nuclear/offbeat.git
   cd offbeat
   git checkout master

Use the ``git checkout`` command to change branches. For example, to switch to
the ``develop`` branch, run:

.. code-block:: bash

   git checkout develop


Compilation
-----------

Compile OFFBEAT using either of the following commands:

.. code-block:: bash

   make

This performs a serial compilation. Alternatively, use:

.. code-block:: bash

   make -j <n>

This performs a parallel compilation, where ``n`` is the number of CPU cores to
use.

By default, OFFBEAT is compiled and installed in the OpenFOAM user applications
directory, ``$FOAM_USER_APPBIN``. Once compilation is complete, OFFBEAT should
be available from the command line:

.. code-block:: bash

   offbeat


Verification
------------

If OFFBEAT is installed correctly, launching the solver should display the
typical OpenFOAM splash screen. For example:

.. code-block:: none

   /*---------------------------------------------------------------------------*\
     =========                 |
     \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
      \\    /   O peration     | Website:  https://openfoam.org
       \\  /    A nd           | Version:  9
        \\/     M anipulation  |
   \*---------------------------------------------------------------------------*/
   Build  : <build_number>
   Exec   : offbeat
   Date   : <date>
   Time   : 11:54:30
   Host   : "pc10115"
   PID    : 319486
   I/O    : uncollated
   Case   : <case_directory>
   nProcs : 1
   sigFpe : Enabling floating point exception trapping (FOAM_SIGFPE).
   fileModificationChecking : Monitoring run-time modified files using timeStampMaster
                              (fileModificationSkew 10)
   allowSystemOperations : Allowing user-supplied system call operations

   // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
   Create time
   ...