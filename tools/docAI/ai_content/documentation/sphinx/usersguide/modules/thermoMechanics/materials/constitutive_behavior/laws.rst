Constitutive laws
=================

This section lists the constitutive laws available in OFFBEAT and in the
thermo-mechanics module used by multi-physics GeN-Foam simulations.

Constitutive laws define a material's stress–strain response, including
elasticity, plasticity, creep, and possible combinations of these behaviours.

Select the constitutive law in the material definition within the
``materials`` section of ``solverDict``.

Specify the model using the ``type`` keyword in the
``constitutiveLaw`` sub-dictionary of the material entry.

.. code-block:: cpp

   materials
   {
       cladding
       {
           type Zircaloy;

           constitutiveLaw
           {
               type misesPlasticCreep;
           }
       }
   }

.. note::

   The legacy keywords ``rheologyModel`` and ``rheologyModelOptions`` are still
   recognised for backward compatibility, but they are deprecated. If either
   is present, OFFBEAT prints a warning. Use the ``constitutiveLaw``
   sub-dictionary instead.

Depending on the selected law, additional sub-model dictionaries may be
required within the ``constitutiveLaw`` block:

* **Yield stress** — required by plasticity laws, such as
  ``misesPlasticity`` and ``misesPlasticCreep``. Available models are listed
  in :doc:`yield_stress`.
* **Creep** — required by creep-capable laws, such as
  ``misesPlasticCreep``. Available models are listed in :doc:`creep`.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following
constitutive laws:

.. toctree::
   :maxdepth: 1
   :caption: Constitutive laws
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/rheology/constitutiveLaws/*