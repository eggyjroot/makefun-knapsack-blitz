"""Compatibility shim: heavy.py was split per helper in v8.

Production code imports reduce/bundles/probe directly; this module
only re-exports the old names lazily for compatibility.
"""

_LAZY = {
    "_reduce": "reduce",
    "_bundles": "bundles",
    "probe_fix": "probe",
}


def __getattr__(name):
    mod_name = _LAZY.get(name)
    if mod_name is None:
        raise AttributeError(name)
    import importlib
    return getattr(importlib.import_module(mod_name), name)
