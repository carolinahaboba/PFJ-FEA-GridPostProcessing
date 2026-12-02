"""Access to the PFJ-FEA package (needed only by the validation tools).

PFJ-FEA is looked for in: the environment variable PFJ_FEA, then a folder PFJ-FEA or
Patellofemoral-Joint-FEA next to this repository (e.g. C:\\AbaqusTemp\\PFJ-FEA next to
C:\\AbaqusTemp\\PFJ-FEA-GridPostProcessing)."""
import importlib
import os
import sys


def pfj_root():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    parent = os.path.dirname(here)
    for p in (os.environ.get("PFJ_FEA"), os.path.join(parent, "PFJ-FEA"),
              os.path.join(parent, "Patellofemoral-Joint-FEA")):
        if p and os.path.isdir(os.path.join(p, "pfj")):
            return p
    raise SystemExit("PFJ-FEA not found next to this repository (folder PFJ-FEA or "
                     "Patellofemoral-Joint-FEA). Clone it there, or set the "
                     "environment variable PFJ_FEA to its folder.")


def pfj(module):
    root = pfj_root()
    if root not in sys.path:
        sys.path.insert(0, root)
    return importlib.import_module("pfj." + module)
