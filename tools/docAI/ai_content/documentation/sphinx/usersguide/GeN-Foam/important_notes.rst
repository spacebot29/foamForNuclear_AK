.. _importantnotes:


Important notes
===============

- The ``master`` branch contains the most stable version of GeN-Foam, whereas the ``develop`` branch contains the latest developments.
- The water-boiling models are still preliminary, incomplete, and in beta testing. In particular, the CHF and post-CHF models have not yet been verified. Use them with caution. At present, the critical heat flux can only be imposed as a constant value; no models or lookup tables have been implemented to predict it.
- The adjoint diffusion solver has been implemented but not tested.
- The discrete-ordinate (SN) solver currently supports steady-state analyses only. Transient analyses can, in principle, be run, but no acceleration techniques have been implemented. Consequently, hundreds of iterations may be required for each time step.
- The ``removeBaffles`` flag in the controlDict may not always work in parallel. This still needs to be tested.
- The detailed temperature profile in the fuel cannot be reconstructed with ``reconstructPar``, because OpenFOAM cannot currently reconstruct FieldFields. Exercise caution when restarting from a reconstructed case, as all information about the fuel temperatures will have been lost.