"""Read a hand-built Abaqus job (.inp written by Abaqus/CAE) and write a model variant that
reproduces its manual choices with the automatic pipeline (for validation):

  * patellar tendon and VI: the exact node positions of the hand-built model (incl. any
    translation of the TENDON-1 / VI-1 instances)
  * patella position (if the patella was moved in CAE)
  * femur coordinate system (*Transform)
  * tibial plane (exact position and orientation)
  * MPFL attachment nodes (the mesh nodes closest to the hand-picked ones)
  * rigid bodies: reference points, masses and rotary inertias of the femur and patella
  * steps and loads: mass scaling per step, tibia load (value, step), quadriceps and MPFL
    connector loads (value, amplitude, incl. amplitudes the template does not have)
  * optionally (job_mesh=True) the femur and patella meshes of the hand-built job itself
Loads, connector stiffnesses, materials and contact are compared and differences printed.

    python -m pfjpost matchmanual "<patient folder path>" --manual "<hand-built Job-####.inp>"
"""
import os
import re

import numpy as np
from scipy.spatial import cKDTree

from .pfj_link import pfj

config, mesh = pfj("config"), pfj("mesh")
_ip = pfj("inp_parts")
parse, _place, _inst_of, _part_xyz = _ip.parse, _ip._place, _ip._inst_of, _ip._part_xyz


# --------------------------------------------------------------------------- matching
def _rigid_offset(A, B, max_shift=10.0, n_sample=80, seed=0):
    """Translation t so that B + t matches A (same mesh, any node numbering, either set may
    contain extra nodes). Identical meshes: every node votes for the same t (exact); then the
    vote is refined on the coinciding nodes."""
    rng = np.random.default_rng(seed)
    tree = cKDTree(A)
    sample = B[rng.choice(len(B), min(n_sample, len(B)), replace=False)]
    votes = {}
    for b, near in zip(sample, tree.query_ball_point(sample, max_shift)):
        for t in np.round((A[near] - b) / 0.02).astype(int):
            k = tuple(t)
            votes[k] = votes.get(k, 0) + 1
    best = np.array(max(votes, key=votes.get)) * 0.02
    t = best
    for _ in range(3):
        d, k = tree.query(B + t)
        ok = d < 0.1
        if ok.sum() < 10:
            break
        t = t + np.median(A[k[ok]] - (B[ok] + t), axis=0)
    # residual: every hand-built node (A) to the nearest node of the moved case mesh. Not the
    # other way round: hand-built jobs keep only the cartilage and skin nodes, so the interior
    # bone nodes of the case mesh have no partner even when the mesh is the same.
    d, _ = cKDTree(B + t).query(A)
    return t, d


def _placement(d, part, case_xyz):
    """(translation of the instance in the hand-built job, median distance of its placed nodes
    to the case mesh moved the same way, note). The translation is read from the job (exact);
    a rotated instance is reduced to the mean shift of its nodes."""
    ids, X, inst = _part_xyz(d, part)
    raw = np.array([d["parts"][part.upper()][i] for i in ids])
    t = np.median(X - raw, axis=0)
    note = ""
    if inst is not None and inst["rot"] is not None:
        t = (X - raw).mean(0)
        note = " (rotated in CAE: only the mean shift is used)"
    dist, _ = cKDTree(np.asarray(case_xyz) + t).query(X)
    return t, float(np.median(dist)), note


def match(cfg, manual_path, job_mesh=False):
    """Returns (variant dict, report lines, soft tissue). job_mesh: B uses the femur and patella
    meshes of the hand-built job (mesh: from_inp), so match against those instead of the
    patient folder's Sculpt meshes."""
    d = parse(manual_path)
    rep, var = [], {}
    f = cfg["files"]
    if job_mesh:
        fem = mesh.from_job_inp(manual_path, "femur")
        pat = mesh.from_job_inp(manual_path, "patella")
        rep.append("meshes     : femur and patella of the hand-built job (the same mesh as A)")
    else:
        fem = mesh.load_part(f["femur_mesh"], "femur")
        pat = mesh.load_part(f["patella_mesh"], "patella")

    # femur / patella position: the instance placement written in the hand-built job (exact,
    # whatever mesh the patient folder has). The node-by-node mesh match is only a check.
    tf, df, mf = _placement(d, "Femur", fem.xyz)
    rep.append("femur      : moved in CAE by %s mm%s (mesh check: median node distance %.3f mm)"
               % (np.round(tf, 3).tolist(), mf, df))
    tp, dp, mp = _placement(d, "Patella", pat.xyz)
    rep.append("patella    : moved in CAE by %s mm%s (mesh check: median node distance %.3f mm)"
               % (np.round(tp, 3).tolist(), mp, dp))
    if df > 0.05 or dp > 0.05:
        rep.append("  NOTE: the femur/patella mesh of the patient folder is not node-for-node the "
                   "hand-built mesh (median distance > 0.05 mm): same geometry, different mesh")
    if np.linalg.norm(tp - tf) > 0.01:
        var.setdefault("patella", {})["translate"] = [round(float(x), 4) for x in tp - tf]

    # soft tissue: exact node positions
    st = {}
    for part, key in (("TENDON", "tendon"), ("VI", "vi")):
        ids, X, inst = _part_xyz(d, part)
        st[key] = X[:400].tolist()
        if inst is not None and (inst["t"].any() or inst["rot"] is not None):
            rep.append("%-10s : instance moved in CAE: translation %s%s"
                       % (part, inst["t"].tolist(),
                          (", rotation %s" % (inst["rot"],)) if inst["rot"] else ""))
        else:
            rep.append("%-10s : not moved in CAE" % part)
    var["soft_tissue"] = {"from_inp": os.path.abspath(manual_path)}
    if np.linalg.norm(tf) > 0.01:          # femur moved in CAE: everything relative to the femur
        var["soft_tissue"]["from_inp_shift"] = [round(float(x), 4) for x in -tf]

    # femur coordinate system
    if d["transform"] is not None:
        x, y = d["transform"][:3], d["transform"][3:6]
        var["femur_csys"] = {"axes": {"x": [round(float(v), 9) for v in x],
                                      "y": [round(float(v), 9) for v in y]}}
        rep.append("femur CSYS : x %s  y %s" % (np.round(x, 4).tolist(), np.round(y, 4).tolist()))

    # tibial plane
    _, pl = _inst_of(d, "PLANE")
    if pl is not None and pl["cyl"]:
        (x0, y0), (x1, y1) = pl["cyl"][0], pl["cyl"][1]
        loc = np.array([[x0, y0, 0.0], [x1, y1, 0.0], [x0, y0, 10.0]])
        g = _place(pl, loc)
        n = np.cross(g[1] - g[0], g[2] - g[0])
        n /= np.linalg.norm(n)
        cart = fem.coords(np.unique(fem.cart[:, 1:])) + tf
        if (cart.mean(0) - g[0]) @ n < 0:
            n = -n
        gap = float(((cart - g[0]) @ n).min())
        var["plane"] = {"point": [round(float(v), 5) for v in g[0] - tf],
                        "normal": [round(float(v), 7) for v in n]}
        rep.append("plane      : normal %s, gap to the femoral cartilage %.3f mm"
                   % (np.round(n, 4).tolist(), gap))

    # MPFL nodes: closest mesh nodes of the case meshes to the hand-picked ones
    fem_skin = np.unique(fem.skin[:, 1:])
    pat_skin = np.unique(pat.skin[:, 1:])
    tf_ = cKDTree(fem.coords(fem_skin) + tf)
    tp_ = cKDTree(pat.coords(pat_skin) + tp)
    Fn, Pn = d["parts"]["FEMUR"], d["parts"]["PATELLA"]
    finst, pinst2 = (_inst_of(d, "Femur")[1], _inst_of(d, "Patella")[1])
    pn, fn, dist = [], [], []
    for a, b in d["wires"]:
        ia, na = a.split(".")
        ib, nb = b.split(".")
        if "PAT" in ia.upper() and "FEM" in ib.upper():
            xp = _place(pinst2, Pn[int(na)][None])[0]
            xf = _place(finst, Fn[int(nb)][None])[0]
            d1, k1 = tp_.query(xp)
            d2, k2 = tf_.query(xf)
            pn.append(int(pat_skin[k1]))
            fn.append(int(fem_skin[k2]))
            dist.append(max(d1, d2))
    if pn:
        var["mpfl"] = {"patella_nodes": pn, "femur_nodes": fn}
        rep.append("MPFL       : %d wires, matched to mesh nodes within %.3f mm" % (len(pn), max(dist)))

    _match_run_settings(cfg, manual_path, tf, var, rep)

    # settings that the variant does not change: just compare
    s = d["settings"]
    rep.append("hand-built loads      : %s" % "; ".join(s.get("loads", [])))
    rep.append("hand-built connectors : %s" % s.get("connector"))
    rep.append("hand-built contact    : pressure-overclosure %s" % s.get("contact_stiffness"))
    for k, v in sorted(s.get("materials", {}).items()):
        rep.append("hand-built material   : %-22s %s" % (k, v))
    return var, rep, st


def _amp_name(line):
    m = re.search(r'AMPLITUDE\s*=\s*("[^"]+"|[^,\s]+)', line, re.I)
    return m.group(1).strip('"') if m else None


def _loads_and_amplitudes(path):
    """Loads of a CAE job per step: {'tibia'|'quad'|'mpfl': (step, value, amplitude)}, the
    mass-scaling dt of each step, and every amplitude {NAME: {name, options, values}}."""
    loads, dts, amps = {}, [], {}
    step, mode, amp = 0, None, None
    with open(path, encoding="latin-1") as f:
        lines = f.read().splitlines()
    for line in lines:
        if line.startswith("**"):
            continue
        u = line.upper().replace(" ", "")
        if line.startswith("*"):
            mode = None
            if u.startswith("*STEP"):
                step += 1
            elif u.startswith("*CLOAD"):
                mode, amp = "cload", _amp_name(line)
            elif u.startswith("*CONNECTORLOAD"):
                mode, amp = "conn", _amp_name(line)
            elif u.startswith("*FIXEDMASSSCALING") and step:
                m = re.search(r"DT=([-+\d.eE]+)", line.replace(" ", ""), re.I)
                dts.append((step, float(m.group(1)) if m else None))
            elif u.startswith("*AMPLITUDE"):
                m = re.search(r'NAME\s*=\s*("[^"]+"|[^,]+)', line, re.I)
                name = m.group(1).strip().strip('"')
                opts = [o.strip() for o in line.split(",")[1:]
                        if not o.strip().upper().startswith("NAME")]
                amps[name.upper()] = {"name": name, "options": ", ".join(opts), "values": []}
                mode = ("amp", name.upper())
            continue
        v = [x.strip() for x in line.split(",") if x.strip()]
        if not v:
            continue
        if isinstance(mode, tuple):
            amps[mode[1]]["values"] += [float(x) for x in v]
        elif mode == "cload" and "RP-TIBIA" in v[0].upper() and len(v) >= 3:
            loads["tibia"] = (step, float(v[2]), amp)
        elif mode == "conn" and len(v) >= 3:
            w = v[0].upper()
            key = "quad" if w.startswith("WIRE-1") else "mpfl" if w.startswith("WIRE-2") else None
            if key:
                loads[key] = (step, float(v[2]), amp)
    return loads, dts, amps


def _template_amp_names(cfg):
    names = set()
    with open(cfg["files"]["template"], encoding="latin-1") as f:
        for line in f:
            m = re.match(r'\*Amplitude,\s*name=("[^"]+"|[^,\s]+)', line, re.I)
            if m:
                names.add(m.group(1).strip('"').upper())
    return names


def _friction(path):
    """{interaction property name: friction coefficient} of a job."""
    out, cur, nxt = {}, None, False
    with open(path, encoding="latin-1") as f:
        for line in f:
            if line.startswith("**"):
                continue
            u = line.strip().upper()
            if nxt and u and not u.startswith("*"):
                out[cur] = float(u.split(",")[0])
                nxt = False
                continue
            nxt = False
            if u.startswith("*SURFACE INTERACTION"):
                m = re.search(r'NAME\s*=\s*"?([^",]+)', line, re.I)
                cur = m.group(1).strip() if m else None
            elif u.startswith("*FRICTION") and cur:
                nxt = True
            elif u.startswith("*") and not u.startswith("*SURFACE BEHAVIOR"):
                cur = None
    return out


def _match_run_settings(cfg, manual_path, tf, var, rep):
    """Rigid bodies, mass scaling, loads and amplitudes of the hand-built job -> var."""
    from . import jobdiff
    A = jobdiff.read(manual_path)
    rig = {}
    for part in ("Femur", "Patella"):
        rp, m, r = jobdiff._rp_xyz(A, part), A["mass"].get(part.upper()), \
            A["rotary"].get(part.upper())
        if rp is None or not m or not r:
            rep.append("%-10s : reference point / mass / rotary inertia not found in the job "
                       "(computed from the mesh)" % part)
            continue
        r = (list(r) + [0.0] * 6)[:6]
        rig[part.lower()] = {"rp": [round(float(x), 6) for x in rp - tf],
                             "mass": float(m[0]), "inertia": [float(x) for x in r]}
        rep.append("%-10s : reference point %s, mass %.4g t (as in the job)"
                   % (part, np.round(rp, 2).tolist(), m[0]))
    if rig:
        var["rigid"] = rig
    loads, dts, amps = _loads_and_amplitudes(manual_path)
    if len(dts) == 3 and all(d is not None for _, d in dts):
        var["steps"] = {"mass_scaling_dt_steps": [d for _, d in dts]}
        rep.append("mass scaling dt per step : %s" % [d for _, d in dts])
    else:
        rep.append("NOTE: mass scaling not read (steps %s): the default is used" % dts)
    ld = {}
    if "tibia" in loads:
        st, val, _ = loads["tibia"]
        ld["tibia_force"], ld["tibia_force_step"] = val, st
    extra, known = {}, _template_amp_names(cfg)
    for key, name in (("quad", "quad_connector"), ("mpfl", "mpfl_connector")):
        if key not in loads:
            continue
        st, val, amp = loads[key]
        ld[name + "_force"] = val
        if st != 3:
            rep.append("NOTE: %s connector load is in step %d of the job (here: squat)" % (key, st))
        if amp:
            ld[name + "_amplitude"] = amp
            if amp.upper() not in known and amp.upper() in amps:
                extra["amp%d" % (len(extra) + 1)] = amps[amp.upper()]
    if ld:
        var["loads"] = ld
        rep.append("loads      : %s" % ", ".join("%s %s" % kv for kv in ld.items()))
    if extra:
        var["amplitudes_extra"] = extra
        rep.append("amplitudes copied from the job: %s"
                   % ", ".join(a["name"] for a in extra.values()))
    fr = _friction(manual_path)
    if fr:
        var["friction"] = fr
        rep.append("friction   : %s (as in the job)"
                   % ", ".join("%s %g" % kv for kv in fr.items()))


def to_yaml(name, var, indent=2):
    """Variant dict -> YAML text under variant_defs: <name>: (lists inline)."""
    out = ["  %s:" % name]

    def emit(d, lev):
        for k, v in d.items():
            pad = " " * (indent * lev)
            if isinstance(v, dict):
                out.append("%s%s:" % (pad, k))
                emit(v, lev + 1)
            elif isinstance(v, (list, tuple)):
                out.append("%s%s: [%s]" % (pad, k, ", ".join(str(x) for x in v)))
            elif isinstance(v, str):
                out.append('%s%s: "%s"' % (pad, k, v.replace("\\", "/")))
            else:
                out.append("%s%s: %s" % (pad, k, v))
    emit(var, 2)
    return "\n".join(out)


def write_variant(case_dir, name, var):
    """Add/replace variant `name` under variant_defs in pfj_case.yaml."""
    path = os.path.join(case_dir, config.CASE_FILE)
    lines = open(path).read().splitlines() if os.path.exists(path) else []
    block = to_yaml(name, var).splitlines()
    try:
        top = next(i for i, l in enumerate(lines) if re.match(r"^variant_defs:\s*(#.*)?$", l))
    except StopIteration:
        lines += ["variant_defs:"] + block
    else:
        i = top + 1
        start = end = None
        while i < len(lines) and (lines[i].startswith(" ") or not lines[i].strip()):
            if re.match(r"^  %s:" % re.escape(name), lines[i]):
                start = i
                end = i + 1
                while end < len(lines) and (lines[end].startswith("    ") or not lines[end].strip()):
                    end += 1
                break
            i += 1
        if start is None:
            lines[top + 1:top + 1] = block
        else:
            lines[start:end] = block
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return path


def write_settings(case_dir, var):
    """Write the matched choices as the patient's own settings (top-level sections of
    pfj_case.yaml, replacing sections of the same name), so that the normal model of that
    folder is the hand-matched model."""
    path = os.path.join(case_dir, config.CASE_FILE)
    lines = open(path).read().splitlines() if os.path.exists(path) else []
    keep, skip = [], False
    for l in lines:
        m = re.match(r"^([A-Za-z_]\w*):", l)
        if m:
            skip = m.group(1) in var
        elif l.strip() and not l.startswith(" "):
            skip = False
        if not skip:
            keep.append(l)
    block = to_yaml("_", var).splitlines()[1:]               # drop the "  _:" line
    keep += [b[4:] for b in block]                           # level 2 -> level 0
    with open(path, "w") as f:
        f.write("\n".join(keep) + "\n")
    return path
