"""Compare the automatic build of a case with a hand-built Abaqus job of the same patient.

    python validation/validate_build.py "<patient folder path>" "<hand-built Job-XXXX.inp>"

Checks: tendon/VI nodes, RP positions, masses, femur CSYS and plane orientation.
"""
import re
import sys
import os

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from pfjpost.pfj_link import pfj  # noqa: E402

config, pipeline = pfj("config"), pfj("pipeline")


def part_block(txt, name):
    m = re.search(r"\*Part, name=%s\n(.*?)\*End Part" % re.escape(name), txt, re.S | re.I)
    return m.group(1) if m else ""


def nodes(block):
    m = re.search(r"\*Node\n(.*?)\n\*", block, re.S)
    a = np.array([[float(x) for x in l.split(",")] for l in m.group(1).splitlines()])
    return a[:, 1:]


def main(case, manual):
    txt = open(manual).read()
    cfg = config.load_case(case)
    if not cfg["side"]:
        cfg["side"] = "L" if "--right" not in sys.argv else "R"
    cfg = config.variant_cfg(cfg, "NoTTO")
    for stem in ("femur", "patella"):        # compare on the same mesh the manual model used
        inp = os.path.join(cfg["case_dir"], "%s_%s.inp" % (stem, cfg["id"]))
        if os.path.exists(inp):
            cfg["files"]["%s_mesh" % stem] = inp
    model = pipeline.build_model(cfg)
    ok = True

    def check(label, err, tol):
        nonlocal ok
        flag = "OK " if err <= tol else "!! "
        ok &= err <= tol
        print("%s %-34s %.3g (tol %.3g)" % (flag, label, err, tol))

    print("\n--- comparison with", os.path.basename(manual))
    for part, key in (("TENDON", "tendon"), ("VI", "vi")):
        ref = nodes(part_block(txt, part))[: model["soft"][key].shape[0] * model["soft"][key].shape[1]]
        check("%s nodes max diff (mm)" % part,
              np.abs(ref - model["soft"][key].reshape(-1, 3)).max(), 1e-3)
    for part, key in (("Femur", "femur_mass"), ("Patella", "patella_mass")):
        b = part_block(txt, part)
        m = re.findall(r"\*Node\n\s*\d+,\s*([-\d.eE]+),\s*([-\d.eE]+),\s*([-\d.eE]+)\n\*Nset, nset=%s-RefPt_" % part, b)
        if m:
            check("%s RP / COM diff (mm)" % part,
                  np.linalg.norm(np.array(m[0], float) - model[key][1]), 0.01)
        mm = re.search(r"\*Mass, elset=[^\n]+\n\s*([-\d.eE]+)", b)
        if mm:
            check("%s mass rel diff" % part, abs(float(mm.group(1)) / model[key][0] - 1), 0.01)
    t = re.search(r"\*Transform, nset=[^\n]+\n([^\n]+)", txt)
    if t:
        v = np.array(t.group(1).split(","), float)
        ang = lambda a, b: np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1)))
        check("femur CSYS x angle (deg)", ang(v[:3], model["csys"]["x"]), 10)
        check("femur CSYS y angle (deg)", ang(v[3:], model["csys"]["y"]), 10)
    print("\nALL OK" if ok else "\nSOME CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
