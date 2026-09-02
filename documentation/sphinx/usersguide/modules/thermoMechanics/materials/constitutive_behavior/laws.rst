Constitutive laws
=================

This section lists the constitutive laws available in OFFBEAT and in the
thermo-mechanics module used within multi-physics GeN-Foam simulations.

Constitutive laws define the stress–strain response of a material,
including elasticity, plasticity, creep, and their possible
combinations.

The constitutive law is selected inside the material definition in the
``materials`` section of ``solverDict``.

The model is selected using the ``type`` keyword inside the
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
   recognised for backward compatibility but are deprecated. If present, OFFBEAT
   prints a warning. Use the ``constitutiveLaw`` sub-dictionary instead.

Depending on the selected law, additional sub-model dictionaries may be
required inside the ``constitutiveLaw`` block:

* **Yield stress** — required by plasticity laws (e.g. ``misesPlasticity``,
  ``misesPlasticCreep``). Available models are listed in :doc:`yield_stress`.
* **Creep** — required by creep-capable laws (e.g. ``misesPlasticCreep``).
  Available models are listed in :doc:`creep`.

-------------------------------------------------------------------------------

The thermo-mechanics module currently provides the following
constitutive laws:

.. toctree::
   :maxdepth: 1
   :caption: Constitutive laws
   :glob:

   ../../../../../../cppapi/generated/offbeatLib/rheology/constitutiveLaws/*