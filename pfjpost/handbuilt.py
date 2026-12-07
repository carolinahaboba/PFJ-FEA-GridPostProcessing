"""Files of a hand-built model (validation only).

* find_files(folder): the hand-built .odb, .inp and .cae in a patient folder
* write_inp_from_cae(...): the job .inp written from the .cae (when only the .cae is there)
"""
import glob
import os
import re

PFJ_MESH = re.compile(r"^(femur|patella)_.*\.inp$|_Volume_\d\.stl$", re.I)


def _top(folder, ext):
    return sorted(f for f in glob.glob(os.path.join(folder, "*" + ext)) if os.path.isfile(f))


def find_files(folder):
    """{'odb', 'inp', 'cae', 'problems'} of the hand-built model in a patient folder.
    One .odb is expected; the .inp is the one with the same name as the .odb, otherwise the
    only job-like .inp; the .cae is the only .cae."""
    out = {"odb": None, "inp": None, "cae": None, "problems": []}
    odbs = _top(folder, ".odb")
    if len(odbs) == 1:
        out["odb"] = odbs[0]
    elif not odbs:
        out["problems"].append("no .odb")
    else:
        out["problems"].append("several .odb: %s" % ", ".join(os.path.basename(o) for o in odbs))
    inps = [f for f in _top(folder, ".inp") if not PFJ_MESH.search(os.path.basename(f))
            and not re.match(r"^(soft_tissue|plane)_", os.path.basename(f), re.I)]
    if out["odb"]:
        same = os.path.splitext(out["odb"])[0] + ".inp"
        if os.path.exists(same):
            out["inp"] = same
    if out["inp"] is None and len(inps) == 1:
        out["inp"] = inps[0]
    caes = _top(folder, ".cae")
    if len(caes) == 1:
        out["cae"] = caes[0]
    if out["inp"] is None and out["cae"] is None:
        out["problems"].append("no job .inp and no .cae")
    return out


CAE_SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "abaqus_cae_to_inp.py")


def write_inp_from_cae(abaqus_cmd, cae, job, out_dir):
    """Ask Abaqus/CAE (no window) to write the input file of `job` from the .cae.
    Returns the .inp path (None if Abaqus did not write it; see cae_to_inp.log)."""
    import subprocess
    os.makedirs(out_dir, exist_ok=True)
    cmd = [abaqus_cmd, "cae", "noGUI=%s" % CAE_SCRIPT, "--", os.path.abspath(cae), job]
    print(">>", " ".join(cmd), "   (in %s)" % out_dir, flush=True)
    if os.name == "nt":
        subprocess.run(" ".join('"%s"' % c if " " in c else c for c in cmd), cwd=out_dir,
                       shell=True)
    else:
        subprocess.run(cmd, cwd=out_dir)
    log = os.path.join(out_dir, "cae_to_inp.log")
    if os.path.exists(log):
        for line in open(log, encoding="latin-1"):
            if line.startswith("WROTE "):
                p = os.path.join(out_dir, line.split(" ", 1)[1].strip())
                if os.path.exists(p):
                    return p
    return None
