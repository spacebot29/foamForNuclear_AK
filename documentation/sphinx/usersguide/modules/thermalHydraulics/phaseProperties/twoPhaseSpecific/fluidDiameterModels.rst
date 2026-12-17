.. _modules_thermalHydraulics_porousMedium_fluidDiameterModels:

Fluid diameter models
^^^^^^^^^^^^^^^^^^^^^

The ``dispersedDiameterModel`` of each fluid gives the diameter :math:`d_k`
of the fluid where it is dispersed. The diameter of the fluid (field
``Dh.<fluid>``) is :math:`\delta_k d_k + (1 - \delta_k) D_h`, with
:math:`\delta_k` its dispersion coefficient (``dispersionModel`` of
``pairGeometryModels``) and :math:`D_h` the hydraulic diameter of the
structure. The diameter of the dispersed fluid is the :math:`d` of the
fluid-fluid drag, interfacial area and interfacial heat-transfer models. The
models and their formulas are listed on the page
:ref:`fluidDiameterModel <fluidDiameterModel>`: the templated ``constant``
and ``byRegime``, ``isothermal`` and ``isomolarBubble`` (bubbles that follow
the pressure, and the pressure and temperature, from a reference state),
``pipeFilm`` and ``WallisFilm`` (liquid films).
