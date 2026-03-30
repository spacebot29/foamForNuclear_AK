"""
foamForNuclear.gui — PyQt6 GUI tools for the 1D-TH pipe network editor.

Usage::

    from foamForNuclear.gui import run_pipe_network_editor
    run_pipe_network_editor()

Or from the command line::

    python -m foamForNuclear.gui
"""

from foamForNuclear.gui.pipe_network_editor import run_pipe_network_editor

__all__ = ["run_pipe_network_editor"]
