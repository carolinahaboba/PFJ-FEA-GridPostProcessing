"""Differences between two Abaqus jobs of the same knee (e.g. hand-built A and PFJ-FEA B).

    python -m pfjpost.jobdiff "<job A.inp>" "<job B.inp>" [--out report.txt]

Compares what decides the result, all in assembly (placed) coordinates:
  * position of femur, patella, tibia, tendon, quadriceps membrane (VI)
  * reference points (rigid-body RPs), masses and rotary inertias
  * MPFL wire ends, tibial plane (point and normal)
  * steps (time, mass scaling, bulk viscosity), amplitudes, boundary conditions and loads
  * materials, connector stiffness, contact stiffness
  * the articular contact surfaces (CARTILAGEART faces of femur and patella) and the contact
    definitions (inclusions, property and initialization assignments, interaction properties)
Lines marked "!!" are differences larger than the tolerance.
"""
import argparse
import os
import re
import sys

import numpy as np
from scipy.spatial import cKDTree

from .pfj_link import pfj

_ip = pfj("inp_parts")
_mesh = pfj("mesh")


# --------------------------------------------------------------------------- reading
def _num(m):
    try:
        return repr(float(m.group(0)))
    except ValueError:
        return m.group(0)


_INST = re.compile(r"(?<![A-Z_\d])(FEMUR|PATELLA|TIBIA|PLANE|TENDON|VI)[-_]1\.")


def _norm(s):
    """Upper case, no spaces, numbers written one way (1. = 1.0 = 1e0), instance prefixes
    written one way (Tibia-1.RP-Tibia = Tibia_1.RP-Tibia = RP-Tibia)."""
    s = _INST.sub("", re.sub(r"\s+", "", s).upper())
    return re.sub(r"(?<![A-Z_\d.\-])[-+]?(\d+\.?\d*|\.\d+)(E[-+]?\d+)?(?![A-Z_\d])", _num, s)


def _contact_row(line):
    """A contact line written one way: the two surfaces of a pair in alphabetical order, the
    tibial plane surface as PLANE (CAE names it Plane or PlaneSurf)."""
    v = [x for x in _norm(line).split(",")]
    v = ["PLANE" if x == "PLANESURF" else x for x in v]
    if len(v) >= 2 and v[0] and v[1]:
        v[:2] = sorted(v[:2])
    return ",".join(v)


def read(path):
    d = _ip.parse(path)
    extra = {"rp": {}, "mass": {}, "rotary": {}, "steps": [], "amp": {}, "blocks": {},
             "contact": {}, "path": path}
    part = step = sint = None
    key = None
    buf = []

    def flush():
        if key is None:
            return
        kind, name = key
        if kind == "amp":
            nums = [float(x) for l in buf for x in l.split(",") if x.strip()]
            extra["amp"][name.upper()] = np.array(nums)
        elif kind == "block":
            extra["blocks"].setdefault(step or "(model)", []).append(
                _norm(name) + "|" + "|".join(_norm(l) for l in buf))
        elif kind == "rp" and buf:
            extra["rp"][name] = int(buf[0].split(",")[0])
        elif kind in ("mass", "rotary") and buf:
            extra[kind][name] = [float(x) for x in buf[0].split(",") if x.strip()]
        elif kind == "contact":
            owner = (sint + ":") if sint and name.upper().startswith(("*FRICTION", "*SURFACE B")) \
                else ""
            head = owner + _norm(name)
            rows = [_contact_row(l) for l in buf]
            if head.startswith("*SURFACEINTERACTION"):
                rows = [r for r in rows if r != "1.0,"]   # out-of-plane thickness 1 = default
            extra["contact"].setdefault(head, set()).update(r for r in rows if r)
        elif kind == "dyn" and buf:
            extra["steps"][-1]["time"] = buf[0].strip()
        elif kind == "bulk" and buf:
            extra["steps"][-1]["bulk"] = _norm(buf[0])

    with open(path, encoding="latin-1") as f:
        for line in f:
            if line.startswith("**"):
                continue
            if line.startswith("*"):
                flush()
                key, buf = None, []
                u = line.upper().strip()
                if u.startswith("*PART"):
                    part = re.search(r"NAME=([^,\s]+)", line, re.I).group(1).upper()
                elif u.startswith("*END PART"):
                    part = None
                elif part and u.startswith("*NSET") and re.search(r"NSET=RP-", u):
                    key = ("rp", part)
                elif part and u.startswith("*MASS"):
                    key = ("mass", part)
                elif part and u.startswith("*ROTARY INERTIA"):
                    key = ("rotary", part)
                elif u.startswith("*AMPLITUDE"):
                    key = ("amp", re.search(r'NAME\s*=\s*("[^"]+"|[^,]+)', line, re.I)
                           .group(1).strip().strip('"'))
                elif u.startswith("*STEP"):
                    m = re.search(r'NAME=("[^"]+"|[^,\s]+)', line, re.I)
                    step = "step %d" % (len(extra["steps"]) + 1)
                    extra["steps"].append({"name": m.group(1).strip('"') if m else step})
                elif u.startswith("*END STEP"):
                    step = None
                elif step and u.startswith("*DYNAMIC"):
                    key = ("dyn", None)
                elif step and u.startswith("*BULK VISCOSITY"):
                    key = ("bulk", None)
                elif step and (u.startswith("*FIXED MASS SCALING") or u.startswith("*VARIABLE MASS")):
                    extra["steps"][-1]["mass_scaling"] = _norm(line)
                elif u.startswith(("*CONTACT INCLUSIONS", "*CONTACT EXCLUSIONS",
                                   "*CONTACT PROPERTY ASSIGNMENT", "*CONTACT INITIALIZATION",
                                   "*CONTACT CLEARANCE", "*CONTACT CONTROLS", "*CONTACT PAIR",
                                   "*SURFACE INTERACTION", "*FRICTION", "*SURFACE BEHAVIOR")):
                    if u.startswith("*SURFACE INTERACTION"):
                        sint = _norm(re.search(r"NAME\s*=\s*(\"[^\"]+\"|[^,]+)", line, re.I)
                                     .group(1).strip('"'))
                    key = ("contact", line.strip())
                elif u.startswith(("*BOUNDARY", "*CLOAD", "*CONNECTOR LOAD", "*CONNECTOR MOTION",
                                   "*INITIAL CONDITIONS")):
                    key = ("block", line.strip())
                continue
            if key is not None:
                buf.append(line.rstrip())
    flush()
    d.update(extra)
    return d


def _placed(d, part):
    try:
        ids, X, inst = _ip._part_xyz(d, part)
        return ids, X, inst
    except KeyError:
        return None, None, None


def _rp_xyz(d, part):
    nid = d["rp"].get(part.upper())
    if nid is None:
        return None
    X = np.asarray(d["parts"][part.upper()][nid], float)[None]
    _, inst = _ip._inst_of(d, part)
    return (_ip._place(inst, X) if inst else X)[0]


def _plane(d):
    _, pl = _ip._inst_of(d, "PLANE")
    if pl is None or not pl["cyl"]:
        return None, None
    (x0, y0), (x1, y1) = pl["cyl"][0], pl["cyl"][1]
    g = _ip._place(pl, np.array([[x0, y0, 0.0], [x1, y1, 0.0], [x0, y0, 10.0]]))
    n = np.cross(g[1] - g[0], g[2] - g[0])
    return g[0], n / np.linalg.norm(n)


def _wire_ends(d):
    out = []
    for a, b in d["wires"]:
        pts = []
        for ref in (a, b):
            inst, _, nid = ref.partition(".")
            i = d["inst"].get(inst)
            if i is None or not nid.isdigit():
                pts = None
                break
            X = np.asarray(d["parts"][i["part"]][int(nid)], float)[None]
            pts.append(_ip._place(i, X)[0])
        if pts:
            out.append(pts)
    return out


def _art_faces(d, part):
    """Centres of the CARTILAGEART faces of femur / patella, in assembly coordinates (None if
    the part or the surface cannot be read)."""
    try:
        p = _mesh.from_job_inp(d["path"], part)
    except (ValueError, KeyError, StopIteration):
        return None
    if not getattr(p, "art_from_job", False):
        return None
    row = {int(e): i for i, e in enumerate(p.cart[:, 0])}
    C = [p.coords(p.cart[[row[int(e)] for e in ids], 1:][:, list(_mesh.HEX_FACES[f])]
                  .ravel()).reshape(-1, 4, 3).mean(1)
         for f, ids in p.cart_art.items() if len(ids)]
    C = np.vstack(C) if C else np.zeros((0, 3))
    _, inst = _ip._inst_of(d, part)
    return _ip._place(inst, C) if inst else C


# --------------------------------------------------------------------------- report
def report(pa, pb):
    A, B = read(pa), read(pb)
    L = ["A = %s" % pa, "B = %s" % pb, ""]

    def row(label, val, tol, unit="mm"):
        flag = "!!" if (val is None or not np.isfinite(val) or val > tol) else "  "
        L.append("%s %-46s %s" % (flag, label, "-" if val is None else "%.3f %s" % (val, unit)))

    L.append("GEOMETRY (assembly coordinates)")
    for part in ("Femur", "Patella", "Tibia"):
        _, XA, ia = _placed(A, part)
        _, XB, ib = _placed(B, part)
        if XA is None or XB is None:
            L.append("!! %-46s missing in %s" % (part, "A" if XA is None else "B"))
            continue
        # B's nodes to A's: a CAE part may keep the nodes of the deleted bone hexes, so A can
        # have nodes that no element uses (and that B does not write)
        d, _ = cKDTree(XA).query(XB)
        row("%s: median distance of B's nodes to A's" % part, float(np.median(d)), 0.5)
        row("%s: 95th percentile of that distance" % part, float(np.percentile(d, 95)), 1.0)
        for name, i in (("A", ia), ("B", ib)):
            if i is not None and (i["t"].any() or i["rot"] is not None):
                L.append("     %s instance in %s moved: translation %s%s" % (
                    part, name, np.round(i["t"], 3).tolist(),
                    (", rotation %s" % (i["rot"],)) if i["rot"] is not None else ""))
    for part in ("TENDON", "VI"):
        ia_, XA, _ = _placed(A, part)
        ib_, XB, _ = _placed(B, part)
        if XA is None or XB is None:
            L.append("!! %-46s missing in %s" % (part, "A" if XA is None else "B"))
            continue
        n = min(len(XA), len(XB))                  # strand nodes first (by node number)
        XA_, XB_ = XA[np.argsort(ia_)][:n], XB[np.argsort(ib_)][:n]
        row("%s: max node difference (first %d nodes)" % (part, n),
            float(np.abs(XA_ - XB_).max()), 0.01)
        if len(XA) != len(XB):
            L.append("     %s has %d nodes in A, %d in B (extra nodes not compared)"
                     % (part, len(XA), len(XB)))
    oa, na = _plane(A)
    ob, nb = _plane(B)
    if na is not None and nb is not None:
        ang = np.degrees(np.arccos(np.clip(abs(na @ nb), -1, 1)))
        row("tibial plane: angle between normals", float(ang), 0.1, "deg")
        row("tibial plane: offset along the normal", float(abs((ob - oa) @ na)), 0.05)
    wa, wb = _wire_ends(A), _wire_ends(B)
    if wa and wb and len(wa) == len(wb):
        row("MPFL: max end-point distance", float(max(
            min(np.linalg.norm(np.array(x) - np.array(y), axis=1).max() for y in wb) for x in wa)), 1.0)
    else:
        L.append("!! MPFL wires: A %d, B %d" % (len(wa), len(wb)))

    L += ["", "CONTACT SURFACES (CARTILAGEART faces, matched by face centre within 0.01 mm)"]
    for part in ("Femur", "Patella"):
        fa, fb = _art_faces(A, part), _art_faces(B, part)
        if fa is None or fb is None:
            L.append("!! %s CARTILAGEART: not readable in %s" % (part, "A" if fa is None else "B"))
            continue
        na = int((cKDTree(fb).query(fa)[0] > 0.01).sum()) if len(fb) else len(fa)
        nb = int((cKDTree(fa).query(fb)[0] > 0.01).sum()) if len(fa) else len(fb)
        L.append("%s %s CARTILAGEART: A %d faces, B %d faces; %d of A's not in B, %d of B's "
                 "not in A" % ("!!" if na or nb else "  ", part, len(fa), len(fb), na, nb))
    ca, cb = A["contact"], B["contact"]
    if ca == cb:
        L.append("   contact definitions: identical (%d keywords)" % len(ca))
    for k in sorted(set(ca) | set(cb)):
        xa, xb = ca.get(k), cb.get(k)
        if xa == xb:
            continue
        if xa is None or xb is None:
            L.append("!! contact %s only in %s" % (k, "B" if xa is None else "A"))
            continue
        L.append("!! contact %s: A %s | B %s" % (k, sorted(xa - xb)[:6], sorted(xb - xa)[:6]))

    L += ["", "RIGID BODIES"]
    for part in ("Femur", "Patella", "Tibia"):
        ra, rb = _rp_xyz(A, part), _rp_xyz(B, part)
        if ra is not None and rb is not None:
            row("%s reference point distance" % part, float(np.linalg.norm(ra - rb)), 0.5)
        else:
            L.append("   %s reference point: A %s, B %s" % (part, ra, rb))
        for k in ("mass", "rotary"):
            ma, mb = A[k].get(part.upper()), B[k].get(part.upper())
            if ma and mb:
                ref = max(max(abs(x) for x in ma), 1e-30)   # relative to the largest term
                rel = max(abs(x - y) / ref for x, y in zip(ma, mb))
                row("%s %s: max relative difference" % (part, k), rel, 0.02, "")
            elif ma or mb:
                L.append("!! %s %s: A %s, B %s" % (part, k, ma, mb))

    L += ["", "STEPS"]
    for i in range(max(len(A["steps"]), len(B["steps"]))):
        sa = A["steps"][i] if i < len(A["steps"]) else {}
        sb = B["steps"][i] if i < len(B["steps"]) else {}
        for k in ("time", "mass_scaling", "bulk"):
            va, vb = sa.get(k), sb.get(k)
            if _norm(str(va)) != _norm(str(vb)):
                L.append("!! step %d (%s / %s) %s: A %s | B %s" % (
                    i + 1, sa.get("name"), sb.get("name"), k, va, vb))
        if sa and sb and all(_norm(str(sa.get(k))) == _norm(str(sb.get(k)))
                             for k in ("time", "mass_scaling", "bulk")):
            L.append("   step %d (%s): same time, mass scaling, bulk viscosity" % (i + 1, sa["name"]))
    names = sorted(set(A["amp"]) | set(B["amp"]))
    for n in names:
        a, b = A["amp"].get(n), B["amp"].get(n)
        if a is None or b is None:
            L.append("   amplitude %s only in %s" % (n, "B" if a is None else "A"))
        elif len(a) != len(b) or np.abs(a - b).max() > 1e-6:
            L.append("!! amplitude %s differs (%d vs %d values)" % (n, len(a), len(b)))
    L.append("   amplitudes compared: %d" % len(names))

    L += ["", "BOUNDARY CONDITIONS AND LOADS (per step, normalised text)"]
    steps_a = [s["name"] for s in A["steps"]]
    steps_b = [s["name"] for s in B["steps"]]
    keys_b = ["(model)"] + ["step %d" % (i + 1) for i in range(len(steps_b))]
    for j, ka in enumerate(["(model)"] + ["step %d" % (i + 1) for i in range(len(steps_a))]):
        kb = keys_b[j] if j < len(keys_b) else None
        xa = set(A["blocks"].get(ka, []))
        xb = set(B["blocks"].get(kb, [])) if kb else set()
        if xa == xb:
            L.append("   %s: identical (%d blocks)" % (ka, len(xa)))
            continue
        for x in sorted(xa - xb):
            L.append("!! %s only in A: %s" % (ka, x[:160]))
        for x in sorted(xb - xa):
            L.append("!! %s only in B: %s" % (ka, x[:160]))

    L += ["", "MATERIALS, CONNECTORS, CONTACT"]
    sa, sb = A["settings"], B["settings"]
    for k in sorted(set(sa.get("materials", {})) | set(sb.get("materials", {}))):
        va, vb = sa.get("materials", {}).get(k), sb.get("materials", {}).get(k)
        if va is None or vb is None:                # defined but not used, e.g. CART_DENS
            L.append("   material %-20s only in %s" % (k, "B" if va is None else "A"))
            continue
        L.append("%s material %-20s A %s | B %s" % ("  " if _norm(str(va)) == _norm(str(vb)) else "!!",
                                                  k, va, vb))
    ca = sorted((sa.get("connector") or {}).values())
    cb = sorted((sb.get("connector") or {}).values())
    L.append("%s connector stiffness  A %s | B %s" % ("  " if ca == cb else "!!", ca, cb))
    L.append("%s contact stiffness    A %s | B %s" % (
        "  " if _norm(str(sa.get("contact_stiffness"))) == _norm(str(sb.get("contact_stiffness")))
        else "!!", sa.get("contact_stiffness"), sb.get("contact_stiffness")))
    la = sorted(_norm(x) for x in sa.get("loads", []))
    lb = sorted(_norm(x) for x in sb.get("loads", []))
    L.append("%s loads                A %s | B %s" % ("  " if la == lb else "!!",
                                                   sa.get("loads"), sb.get("loads")))
    return "\n".join(L)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m pfjpost.jobdiff", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("job_a")
    ap.add_argument("job_b")
    ap.add_argument("--out", help="also write the report to this file")
    a = ap.parse_args(argv)
    for p in (a.job_a, a.job_b):
        if not os.path.exists(p):
            raise SystemExit("Not found: %s" % p)
    txt = report(a.job_a, a.job_b)
    print(txt)
    if a.out:
        with open(a.out, "w") as f:
            f.write(txt + "\n")
        print("\nSaved in %s" % a.out)


if __name__ == "__main__":
    sys.exit(main())
