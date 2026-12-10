_LAZY = {"solve_big": "big", "_fix_core": "core", "_density_sorted": "core", "_lp_ub_sorted": "core", "_solve_core": "core", "_u2_bound": "core",}
def __getattr__ (name):
 mod_name = _LAZY.get (name)
 if mod_name is None:
  raise AttributeError (name)
 import importlib
 return getattr (importlib.import_module (mod_name), name)
