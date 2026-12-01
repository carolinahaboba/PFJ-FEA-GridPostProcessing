"""Access to the PFJ-FEA package (needed only by the validation tools).

PFJ-FEA is looked for in: the environment variable PFJ_FEA, then the folder PFJ-FEA next to
this repository (e.g. C:\\AbaqusTemp\\PFJ-FEA next to C:\\AbaqusTemp\\PFJ-FEA-RushPostProcessing)."""
import importlib
import os
import sys


def pfj_root():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    for p in (os.environ.get("PFJ_FEA"), os.path.join(os.path.dirname(here), "PFJ-FEA")):
        if p and os.path.isdir(os.path.join(p, "pfj")):
            return p
    raise SystemExit("PFJ-FEA not found next to this repository. Clone it there, or set the "
                     "environment variable PFJ_FEA to its folder.")


def pfj(module):
    root = pfj_root()
    if root not in sys.path:
        sys.path.insert(0, root)
    return importlib.import_module("pfj." + module)
