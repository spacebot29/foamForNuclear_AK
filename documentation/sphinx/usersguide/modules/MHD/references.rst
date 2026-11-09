.. _usersguide_MHD_references:

References and credits
======================

.. rubric:: Credits

The MHD module (``onePhaseMHD``, ``solidConduction`` (since replaced by
``electricalConduction``), ``sigmaModel``,
``thinConductiveWall``, ``integralHartmann`` and ``electricallyCoupledMixed``)
was developed by **Igor Morozov** (EPFL) during his MSc thesis at ETH Zürich
(:ref:`Morozov, 2026 <MOROZOV2026>`), supervised by Mathieu Hursin (EPFL),
Alessandro Scolaro (PSI) and **Giovanni Nervi** (EPFL). Giovanni Nervi
integrated the module into foamForNuclear. In 2026, **Carlo Fiorina** (Texas
A&M University) fixed the module and prepared it for the merge into the
``develop`` branch. He wrote ``electricalConduction``, which reduces the
former ``solidConduction`` of I. Morozov and G. Nervi to its electrical part
(heated walls are ``extendedThermoMechanics`` regions), and contributed to
``onePhaseMHD`` (the conservative face current, the non-orthogonal current
correction, the iteration of the coupling with wall regions, the magnetic
time-step limit, the thin-wall corner check), to
``electricallyCoupledMixed`` (the neighbour from the field entry, the
relaxation of the neighbour potential and the coupling residual), and to
``thinConductiveWall`` and ``integralHartmann`` (the implementation of the
implicit wall current that G. Nervi proposed, and
``maxUncoupledFraction``). He also
wrote the OFFBEAT polynomial properties and output selection used by heated
walls, MHD in the Python API, the tutorials and this documentation.

When you use the module, please cite the thesis and the foamForNuclear paper
(:ref:`Nervi et al., 2026 <NERVI2026106250>`). The BibTeX entry of the
thesis is ``MOROZOV2026`` in ``documentation/doxygen/files/references.bib``.

-------------------------------------------------------------------------------

.. rubric:: Method

The thesis, the current-conservative scheme and the wall models are listed
in :ref:`theory_references` (section *Magnetohydrodynamics*):

* :ref:`Morozov (2026) <MOROZOV2026>`: the MHD module, its formulation,
  verification and validation;
* :ref:`Ni et al. (2007) <NI2007205>`: current-conservative scheme on
  collocated meshes;
* :ref:`Siriano et al. (2024) <SIRIANO2024114216>`: structure of a
  multi-region MHD solver in OpenFOAM, followed by ``onePhaseMHD``;
* :ref:`Müller and Bühler (2001) <MULLER2001>`: MHD duct flows, thin-wall
  condition, pressure-drop coefficients;
* :ref:`Bühler (1995) <BUHLER1995>` and :ref:`Leboucher (1999) <LEBOUCHER1999181>`:
  integral treatment of the Hartmann layers.

-------------------------------------------------------------------------------

.. rubric:: Reference solutions and experiments

.. _SHERCLIFF1953136:

- J. A. Shercliff, "`Steady motion of conducting fluids in pipes under
  transverse magnetic fields <https://doi.org/10.1017/S0305004100028139>`_",
  Mathematical Proceedings of the Cambridge Philosophical Society, vol. 49,
  no. 1, pp. 136-144, 1953.

  - Relevance - Analytical solution for a duct with insulating walls
    (Shercliff's flow), used for verification.

.. _HUNT1965577:

- J. C. R. Hunt, "`Magnetohydrodynamic flow in rectangular ducts
  <https://doi.org/10.1017/S0022112065000344>`_", Journal of Fluid
  Mechanics, vol. 21, no. 4, pp. 577-590, 1965.

  - Relevance - Analytical solution for a duct with conducting Hartmann walls
    and insulating side walls (Hunt's flow), used for verification and in
    the MHD tutorials (``2D_HuntFlow`` and the two tutorials with explicit
    walls).

.. _SLOAN1966439:

- D. M. Sloan and P. Smith, "`Magnetohydrodynamic flow in a rectangular pipe
  between conducting plates <https://doi.org/10.1002/zamm.19660460705>`_",
  ZAMM - Journal of Applied Mathematics and Mechanics, vol. 46, no. 7,
  pp. 439-443, 1966.

  - Relevance - Solution for Hartmann walls of finite conductivity, used for
    verification.

.. _SMOLENTSEV201565:

- S. Smolentsev et al., "`An approach to verification and validation of MHD
  codes for fusion applications <https://doi.org/10.1016/j.fusengdes.2014.04.049>`_",
  Fusion Engineering and Design, vol. 100, pp. 65-72, 2015.

  - Relevance - Benchmark problems for MHD codes; case A (fully developed
    duct flow, Table I) and problem B2 (the ALEX duct leaving a magnet)
    used for verification.

.. _REED1987:

- C. B. Reed, B. F. Picologlou, T. Q. Hua and J. S. Walker, "`ALEX results -
  A comparison of measurements from a round and a rectangular duct with 3-D
  code predictions <https://www.osti.gov/biblio/5332375>`_", 12th IEEE
  Symposium on Fusion Engineering, Monterey, CA, 1987 (Argonne National
  Laboratory report CONF-871007-90).

  - Relevance - Field of the ALEX magnet along the duct, imposed in
    benchmark B2.

.. _HUA1988TM228:

- T. Q. Hua, J. S. Walker, B. F. Picologlou and C. B. Reed,
  "`Three-dimensional MHD flows in rectangular ducts of liquid-metal-cooled
  blankets <https://www.osti.gov/biblio/6789158>`_", Argonne National
  Laboratory, report ANL/FPP/TM-228, 1988.

  - Relevance - Measurements and three-dimensional code predictions of
    benchmark B2.

.. _COURTESSOLE2024A6:

- C. Courtessole, H.-J. Brinkmann and L. Bühler, "`Experimental investigation
  on magneto-convective flows around two differentially heated horizontal
  cylinders <https://doi.org/10.1017/jfm.2024.591>`_", Journal of Fluid
  Mechanics, vol. 993, A6, 2024.

  - Relevance - Experiment used for the validation of buoyant MHD flow in the
    thesis.

.. _MISTRANGELO20232005:

- C. Mistrangelo, L. Bühler, H.-J. Brinkmann, C. Courtessole, V. Klüber and
  C. Koehly, "`Magneto-convective flows around two differentially heated
  cylinders <https://doi.org/10.1007/s00231-023-03350-2>`_", Heat and Mass
  Transfer, vol. 59, no. 11, pp. 2005-2021, 2023.

  - Relevance - Simulations of the same configuration, used for comparison in
    the thesis.
