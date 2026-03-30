try:
    import openmc.mgxs as _  # noqa: F401 — ensure submodule is loaded
    from .MultiGroupXS import *
    from .MultiGroupXSManager import *
except (ModuleNotFoundError, AttributeError, ImportError):
    pass
