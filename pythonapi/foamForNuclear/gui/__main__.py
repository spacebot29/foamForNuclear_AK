import os
os.environ.setdefault("LIBGL_ALWAYS_SOFTWARE", "1")  # fallback software renderer over X11
from foamForNuclear.gui.pipe_network_editor import run_pipe_network_editor
run_pipe_network_editor()
