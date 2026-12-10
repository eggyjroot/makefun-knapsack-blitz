_LAZY = {"_reduce": "reduce", "_bundles": "bundles", "probe_fix": "probe",}
def __getattr__ (name):
 mod_name = _LAZY.get (name)
 if mod_name is None:
  raise AttributeError (name)
 import importlib
 return getattr (importlib.import_module (mod_name), name)
