"""Verification cohort: for every patient, models B, C and D against the hand-built model A.

    python -m pfjpost.cohort <step> "<cohort folder>" [options]

  A  hand-built model (Abaqus/CAE), run to the end                     -> the reference
  B  PFJ-FEA with the MRI points and every hand-made choice of A: tendon and quadriceps
     membrane as moved in A, patella position, femur axes, tibial plane, MPFL nodes
                                                                      -> error of the pipeline
  C  PFJ-FEA with the MRI points, no further edits                    -> effect of the hand edits
  D  PFJ-FEA without the MRI points (landmarks proposed on the segmentations)
                                                                      -> effect of no MRI

Folders: <cohort folder>\\<patient>\\A, B, C, D. Each of A, B, C, D holds the 5 STLs (and the
point folders, not needed in D); A also holds the hand-built job: one .odb and its .inp
and/or the .cae. Knee sides: from a .txt file in the cohort folder that lists the patients
with (L) / (R), from the STL names (..._FEMB_L.stl) or from the VM/VL points.

Steps (each one skips what is already done, so it can be repeated after a crash or a fix):
  status    table: patients x steps (done / not yet / failed)
            (prepare also writes B\\pfj_out\\A_vs_B_jobs.txt: what still differs between the
            jobs of A and B, see python -m pfjpost.jobdiff)
  prepare   knee side, Sculpt meshes (made once in C, copied to D; B uses the femur and
            patella meshes of A's job), hand-built .inp
            (from the .cae if needed), B settings from A, D settings, build of B, C, D, and
            the QC overview page -> look at it before `run`
  run       runs B, C and D where not finished (unattended, one after the other)
  extract   CSVs of B, C, D and of the hand-built .odb of A
  compare   per patient: B, C, D vs A; C, D vs B; D vs C (in <patient>\\compare_ABCD\\vs_A,
            vs_B, vs_C) + cohort tables and figures (cohort_out\\)
  summary   only the cohort tables and figures
  all       run + extract + compare

Patients listed in <cohort folder>\\cohort_exclude.txt (one folder name per line, "# reason"
allowed) are skipped. --patients P1 P2 limits a step to some patients, --models B to some
models (e.g. only B against A).
"""
import argparse
import csv
import glob
import html
import os
import shutil
import subprocess
import sys

from . import handbuilt
from .pfj_link import pfj, pfj_root

BUILT = ["B", "C", "D"]                                  # models made with PFJ-FEA
NICE = {"A": "A: hand-built", "B": "B: auto + hand edits of A", "C": "C: auto, MRI points",
        "D": "D: auto, no MRI points"}
OUT = "cohort_out"
CMP = "compare_ABCD"


# --------------------------------------------------------------------------- patients
def _has_stl(folder):
    """Folder with a femur bone STL (123_FEM-B.stl, 123_FEMB_L.stl, ...)."""
    if not os.path.isdir(folder):
        return False
    try:
        return pfj("config").find_stl(folder, "femur_bone_stl", required=False) is not None
    except FileNotFoundError:                    # several candidates: reported by `status`
        return True


def patients(root, only=None, with_excluded=False, quiet=False):
    excl = {}
    p = os.path.join(root, "cohort_exclude.txt")
    if os.path.exists(p):
        for line in open(p):
            name, _, why = line.partition("#")
            if name.strip():
                excl[name.strip()] = why.strip()
    out = []
    for d in sorted(os.listdir(root)):
        full = os.path.join(root, d)
        if not os.path.isdir(full) or d == OUT:
            continue
        if not any(_has_stl(os.path.join(full, m)) for m in "ABCD"):
            continue
        if only and d not in only:
            continue
        if d in excl and not with_excluded:
            if not quiet:
                print("  %s: excluded (%s)" % (d, excl[d] or "cohort_exclude.txt"))
            continue
        out.append(full)
    if not out:
        raise SystemExit("No patient folders in %s (expected <patient>\\A, B, C, D with the "
                         "STLs)" % root)
    return out


def labels(root):
    """Anonymous labels P01, P02 ... (sorted folder names, excluded ones included so the
    labels never change); the key is written to cohort_out/patient_key.csv."""
    names = [os.path.basename(p) for p in patients(root, with_excluded=True, quiet=True)]
    lab = {n: "P%02d" % (i + 1) for i, n in enumerate(names)}
    os.makedirs(os.path.join(root, OUT), exist_ok=True)
    with open(os.path.join(root, OUT, "patient_key.csv"), "w") as f:
        f.write("label,patient_folder\n")
        for n in names:
            f.write("%s,%s\n" % (lab[n], n))
    return lab


def _dir(case, m):
    return os.path.join(case, m)


def _cfg(folder):
    return pfj("config").load_case(folder)


def _model(case, m):
    """PFJ-FEA settings of model m (B, C or D): its normal (NoTTO) model."""
    c = pfj("config")
    return c.variant_cfg(c.load_case(_dir(case, m)), "NoTTO")


def _hb(case):
    """Hand-built files in A; the .inp written from the .cae is used when there is no .inp."""
    a = _dir(case, "A")
    if not os.path.isdir(a):
        return {"odb": None, "inp": None, "cae": None, "problems": ["no folder A"]}
    f = handbuilt.find_files(a)
    if f["inp"] is None:
        cand = glob.glob(os.path.join(a, "pfj_out", "handbuilt", "*.inp"))
        if len(cand) == 1:
            f["inp"] = cand[0]
    return f


def _hb_out(case, hb):
    name = os.path.splitext(os.path.basename(hb["odb"]))[0]
    return os.path.join(_dir(case, "A"), "pfj_out", "extracted", name, "OUT")


def _sta_state(folder, job):
    sta = os.path.join(folder, job + ".sta")
    if not os.path.exists(sta):
        return "missing"
    inp = os.path.join(folder, job + ".inp")
    if os.path.exists(inp) and os.path.getmtime(inp) > os.path.getmtime(sta):
        return "missing"                       # rebuilt after that run: the run is out of date
    txt = open(sta, errors="ignore").read()
    if "COMPLETED SUCCESSFULLY" in txt.upper():
        return "done"
    if os.path.exists(os.path.join(folder, job + ".lck")):
        return "running"
    return "failed"


def _sta_error(folder, job):
    """First Abaqus error of a job (with its continuation line and the time it happened)."""
    sta = os.path.join(folder, job + ".sta")
    if not os.path.exists(sta):
        return ""
    lines = open(sta, errors="ignore").read().splitlines()
    for i, l in enumerate(lines):
        if "***ERROR" in l:
            txt = " ".join(x.strip() for x in lines[i:i + 3] if x.strip() and "***ERROR" not in x
                           or x is l)
            last = [x for x in lines[:i] if x.strip()[:1].isdigit()]
            when = ("; last increment: " + " ".join(last[-1].split()[:4])) if last else ""
            return (txt + when)[:300]
    return ""


def _has_csvs(folder):
    return bool(glob.glob(os.path.join(folder, "peak_track*.csv")))


def _csvs_current(vc):
    """CSVs of a model that exist and were extracted after its last run."""
    out = os.path.join(vc["out_dir"], "OUT")
    f = glob.glob(os.path.join(out, "peak_track*.csv"))
    if not f or _sta_state(vc["out_dir"], vc["job"]) != "done":
        return False
    return os.path.getmtime(f[0]) >= os.path.getmtime(os.path.join(vc["out_dir"], vc["job"] + ".sta"))


def _b_ready(case):
    """B has A's settings and A's femur/patella meshes (mesh: from_inp)."""
    return (os.path.exists(os.path.join(_dir(case, "B"), "pfj_out", "B_from_A.txt"))
            and bool((_cfg(_dir(case, "B")).get("mesh") or {}).get("from_inp")))


def state(case):
    s = {}
    hb = _hb(case)
    s["A job"] = "done" if hb["odb"] and hb["inp"] else (
        "from .cae" if hb["odb"] and hb["cae"] else "; ".join(hb["problems"]) or "missing")
    for m in "ABCD":
        if not _has_stl(_dir(case, m)):
            s["A job" if m == "A" else "build " + m] = "no STLs in %s" % m
    try:
        side = str(_cfg(_dir(case, "C"))["side"]).upper()
        s["side"] = side if side in ("L", "R") else "missing"
        s["meshes"] = "done" if all(_cfg(_dir(case, m))["files"]["femur_mesh"] for m in BUILT) \
            else "missing"
    except Exception as e:
        s["files"] = "error: %s" % e
        return s
    s["B from A"] = "done" if _b_ready(case) else "missing"
    for m in BUILT:
        vc = _model(case, m)
        s["build " + m] = "done" if os.path.exists(os.path.join(vc["out_dir"], vc["job"] + ".inp")) \
            else "missing"
        s["run " + m] = _sta_state(vc["out_dir"], vc["job"])
        s["csv " + m] = "done" if _csvs_current(vc) else "missing"
    s["csv A"] = "done" if hb["odb"] and _has_csvs(_hb_out(case, hb)) else "missing"
    s["compare"] = "done" if glob.glob(os.path.join(case, CMP, "vs_A", "compare_errors_*.csv")) \
        else "missing"
    return s


# --------------------------------------------------------------------------- running tools
def _py(module, args):
    """python -m <module> ... (pfj runs in the PFJ-FEA folder). The output is shown as it
    comes; returns (ok, last error line) so that the cohort log says why a step failed."""
    cwd = pfj_root() if module == "pfj" else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cmd = [sys.executable, "-m", module] + args
    print(">>", " ".join('"%s"' % c if " " in c else c for c in cmd), flush=True)
    p = subprocess.Popen(cmd, cwd=cwd, env=dict(os.environ, PFJ_FEA=pfj_root()),
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    last = error = ""
    for raw in p.stdout:
        line = raw.decode("utf-8", "replace").rstrip()
        print(line, flush=True)
        if line.strip() and not line.startswith(" "):
            last = line.strip()
            if "Error:" in line or line.startswith("SystemExit"):
                error = last                          # e.g. FileNotFoundError: Point folder...
    p.wait()
    return p.returncode == 0, ("" if p.returncode == 0 else (error or last)[-300:])


class Book:
    """cohort_out/cohort_log.csv: one line per action."""

    def __init__(self, root):
        self.path = os.path.join(root, OUT, "cohort_log.csv")
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        if not os.path.exists(self.path):
            with open(self.path, "w") as f:
                f.write("time,patient,step,result,note\n")

    def add(self, case, step, ok, note=""):
        import datetime
        with open(self.path, "a") as f:
            f.write('%s,%s,%s,%s,"%s"\n' % (datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
                                            os.path.basename(case), step,
                                            "ok" if ok else "FAILED", note.replace('"', "'")))
        print("  [%s] %s %s %s" % (os.path.basename(case), step, "ok" if ok else "FAILED", note))


# --------------------------------------------------------------------------- steps
def step_status(root, a):
    rows = [(os.path.basename(c), state(c)) for c in patients(root, a.patients, True)]
    cols = []
    for _, s in rows:
        cols += [k for k in s if k not in cols]
    sym = {"done": "ok", "missing": ".", "failed": "FAIL", "running": "run"}
    w = max(len(n) for n, _ in rows) + 2
    print("".join(["%-*s" % (w, "patient")] + ["%-10s" % c[:9] for c in cols]))
    for n, s in rows:
        print("".join(["%-*s" % (w, n)] + ["%-10s" % sym.get(s.get(c, ""), s.get(c, ""))[:9]
                                           for c in cols]))
    print("\nok = done   . = not yet   FAIL = Abaqus did not finish (see the .msg / .sta)")
    for n, s in rows:
        for k, v in s.items():
            if v not in sym and len(v) > 9:
                print("  %s, %s: %s" % (n, k, v))
    p = os.path.join(root, "cohort_exclude.txt")
    if os.path.exists(p):
        print("Excluded (cohort_exclude.txt): %s" % ", ".join(
            l.split("#")[0].strip() for l in open(p) if l.split("#")[0].strip()))


def _sides_file(root):
    """Knee sides from a text file in the cohort folder (e.g. validation.txt): every line that
    names a patient folder and (L) / (R) (also L / R / left / right)."""
    import re
    names = [os.path.basename(p) for p in patients(root, with_excluded=True, quiet=True)]
    out = {}
    for p in glob.glob(os.path.join(root, "*.txt")):
        if os.path.basename(p).lower() == "cohort_exclude.txt":
            continue
        for line in open(p, errors="ignore"):
            for n in names:
                if re.search(r"(^|[^A-Za-z0-9])%s([^A-Za-z0-9]|$)" % re.escape(n), line):
                    rest = line.replace(n, " ")
                    m = re.search(r"\(\s*([LR])\s*\)|(?<![A-Za-z])([LR])(?![A-Za-z])|"
                                  r"\b(left|right)\b", rest, re.I)
                    if m:
                        out[n] = (m.group(1) or m.group(2) or m.group(3))[0].upper()
    return out


def _ensure_side(case, listed):
    """Knee side: pfj_case.yaml, else the sides file (validation.txt), else the STL names
    (_L / _R), else the VM/VL points, else asked. Saved in A, B, C and D; disagreements
    between the sources are printed."""
    name = os.path.basename(case)
    found = {}
    for m in "CBAD":
        if _has_stl(_dir(case, m)):
            cfg = _cfg(_dir(case, m))
            s = str(cfg["side"]).upper()
            if s in ("L", "R"):
                found.setdefault("pfj_case.yaml of %s" % m, s)
            if cfg.get("stl_side"):
                found.setdefault("STL names", cfg["stl_side"])
    if name in listed:
        found["sides file"] = listed[name]
    if not found:
        pl = pfj("pipeline")
        for m in "CBA":
            try:
                s = pl.landmarks.detect_side(pl.read_points(_cfg(_dir(case, m))))
            except Exception:
                s = None
            if s in ("L", "R"):
                found["VM/VL points of %s" % m] = s
                break
    pick = [k for k in found if k.startswith("pfj_case")] + \
        [k for k in ("sides file", "STL names") if k in found] + \
        [k for k in found if k.startswith("VM/VL")]
    side = found[pick[0]] if pick else None
    how = pick[0] if pick else "typed"
    if side and not how.startswith("pfj_case") and len(set(found.values())) > 1:
        print("  %s: the sources disagree on the knee side: %s" % (
            name, ", ".join("%s says %s" % kv for kv in found.items())))
        side, how = None, "typed (sources disagreed)"
    while side not in ("L", "R"):
        side = input("Patient %s: LEFT or RIGHT knee? [L/R]: " % name).strip().upper()[:1]
    for m in "ABCD":
        if _has_stl(_dir(case, m)) and str(_cfg(_dir(case, m))["side"]).upper() != side:
            pfj("config").save_side(_dir(case, m), side)
    clash = {k: v for k, v in found.items() if v != side}
    print("  %s: knee side %s (from %s)%s" % (name, side, how, (
        "   note: %s say %s" % (", ".join(clash), "/".join(sorted(set(clash.values())))))
        if clash else ""))


def _meshes(case, book):
    """Sculpt once (in C) and copy the meshes to B and D: the three models share one mesh."""
    C = _cfg(_dir(case, "C"))
    if not (C["files"]["femur_mesh"] and C["files"]["patella_mesh"]):
        ok, err = _py("pfj", ["sculpt", _dir(case, "C")])
        book.add(case, "sculpt", ok, err)
        if not ok:
            return False
        C = _cfg(_dir(case, "C"))
    for m in ("B", "D"):
        X = _cfg(_dir(case, m))
        if X["files"]["femur_mesh"] and X["files"]["patella_mesh"]:
            continue
        for key in ("femur_mesh", "patella_mesh"):
            shutil.copy(C["files"][key], _dir(case, m))
        book.add(case, "meshes C -> %s" % m, True)
    return True


def _b_from_a(case, hb, book):
    """B = A's hand-made choices as B's own settings (pfj_case.yaml)."""
    from . import match_manual
    try:
        var, rep, _ = match_manual.match(_cfg(_dir(case, "B")), hb["inp"], job_mesh=True)
        match_manual.write_settings(_dir(case, "B"), var)
        # B uses A's own femur and patella meshes: B vs A then tests only the automatic set-up
        pfj("config").set_case_value(_dir(case, "B"), "mesh", "from_inp",
                                     '"%s"' % os.path.abspath(hb["inp"]).replace("\\", "/"))
        # A ran with its own articular surface: no surface repair on A's mesh
        pfj("config").set_case_value(_dir(case, "B"), "mesh", "repair_articular", "false")
        os.makedirs(os.path.join(_dir(case, "B"), "pfj_out"), exist_ok=True)
        with open(os.path.join(_dir(case, "B"), "pfj_out", "B_from_A.txt"), "w") as f:
            f.write("Model B = hand-made choices of the hand-built job %s\n" % hb["inp"]
                    + "\n".join(rep) + "\n")
        warn = [l.strip() for l in rep if "WARNING" in l]
        book.add(case, "B from A", True, " | ".join(warn))
        return True
    except Exception as e:
        book.add(case, "B from A", False, str(e))
        return False


def _d_settings(case):
    """D = landmark points proposed on the segmentations (as the AutoPoints variant)."""
    conf = pfj("config")
    d = _dir(case, "D")
    path = os.path.join(d, conf.CASE_FILE)
    txt = open(path).read() if os.path.exists(path) else ""
    if "points_source: proposal" not in txt:
        with open(path, "a") as f:
            f.write("%spoints_source: proposal   # model D: no MRI points\n"
                    % ("" if txt.endswith("\n") or not txt else "\n"))
    conf.set_case_value(d, "soft_tissue", "geometry", "points")


def step_prepare(root, a):
    book = Book(root)
    cases = patients(root, a.patients)
    print("Knee sides (asked now if nothing tells, so nothing waits later):")
    listed = _sides_file(root)
    for c in cases:
        _ensure_side(c, listed)
    for c in cases:
        print("\n=== %s ===" % os.path.basename(c))
        missing = [m for m in "ABCD" if not _has_stl(_dir(c, m))]
        if missing:
            book.add(c, "folders", False, "no STLs in %s" % ", ".join(missing))
            continue
        if not _meshes(c, book):
            continue
        hb = _hb(c)
        if hb["inp"] is None and hb["cae"]:
            job = os.path.splitext(os.path.basename(hb["odb"]))[0] if hb["odb"] else None
            p = handbuilt.write_inp_from_cae(_cfg(_dir(c, "A"))["abaqus"]["command"], hb["cae"],
                                             job, os.path.join(_dir(c, "A"), "pfj_out", "handbuilt"))
            book.add(c, "A: .inp from .cae", bool(p),
                     p or "see A\\pfj_out\\handbuilt\\cae_to_inp.log")
            hb = _hb(c)
        if hb["inp"] is None:
            book.add(c, "A: hand-built job", False, "; ".join(hb["problems"]) or "no .inp")
        b_new = False
        if hb["inp"] is not None and (a.redo or not _b_ready(c)):
            b_new = _b_from_a(c, hb, book)              # new B settings: B is built again
        _d_settings(c)
        for m in ("B", "C"):                         # landmark folders needed by B and C
            try:
                pfj("config").check_points(_cfg(_dir(c, m)))
            except FileNotFoundError as e:
                book.add(c, "points " + m, False, str(e).splitlines()[0])
        for m in BUILT:
            if m == "B" and not _b_ready(c):
                continue
            vc = _model(c, m)
            if os.path.exists(os.path.join(vc["out_dir"], vc["job"] + ".inp")) and not a.redo \
                    and not (m == "B" and b_new):
                continue
            ok, err = _py("pfj", ["build", _dir(c, m)])
            book.add(c, "build " + m, ok, err)
            if ok and m == "B" and hb["inp"]:               # what still differs between A and B
                try:
                    from . import jobdiff
                    txt = jobdiff.report(hb["inp"], os.path.join(vc["out_dir"], vc["job"] + ".inp"))
                    rep = os.path.join(_dir(c, "B"), "pfj_out", "A_vs_B_jobs.txt")
                    with open(rep, "w") as f:
                        f.write(txt + "\n")
                    n = sum(1 for l in txt.splitlines() if l.startswith("!!"))
                    book.add(c, "A vs B jobs", n == 0, "%d differences flagged, see %s" % (n, rep))
                except Exception as e:
                    book.add(c, "A vs B jobs", False, str(e))
    path = qc_page(root, cases)
    print("\nQC overview: %s\nLook at every model before `run`. To leave a patient out, add its "
          "folder name to %s" % (path, os.path.join(root, "cohort_exclude.txt")))


def _warnings(report):
    if not os.path.exists(report):
        return []
    return [l.strip() for l in open(report, errors="ignore") if "WARNING" in l.upper()]


def qc_page(root, cases):
    """cohort_out/qc_overview.html: the QC image of B, C and D, with the warnings."""
    lab = labels(root)
    out = os.path.join(root, OUT, "qc_overview.html")
    rows = []
    for c in cases:
        name = os.path.basename(c)
        cells = []
        for m in BUILT:
            try:
                vc = _model(c, m)
            except Exception as e:
                cells.append("<td><b>%s</b><br><em>%s</em></td>" % (NICE[m], html.escape(str(e))))
                continue
            img = os.path.join(vc["out_dir"], "qc_model.png")
            w = _warnings(os.path.join(vc["out_dir"], "build_report.txt"))
            if m == "B":
                w = _warnings(os.path.join(_dir(c, "B"), "pfj_out", "B_from_A.txt")) + w
            rel = os.path.relpath(img, os.path.dirname(out)).replace("\\", "/")
            body = ('<a href="%s"><img src="%s"></a>' % (rel, rel)) if os.path.exists(img) \
                else "<em>not built</em>"
            cells.append("<td><b>%s</b><br>%s%s</td>" % (
                html.escape(NICE[m]), body,
                "".join('<div class="w">%s</div>' % html.escape(x) for x in w)))
        rows.append('<tr><th>%s<br><small>%s</small></th>%s</tr>' % (
            lab.get(name, ""), html.escape(name), "".join(cells)))
    with open(out, "w") as f:
        f.write("""<!doctype html><meta charset="utf-8"><title>Cohort QC</title>
<style>body{font-family:Segoe UI,Helvetica,Arial,sans-serif;margin:16px;background:#fff;color:#191919}
table{border-collapse:collapse}td,th{border:1px solid #d0d7de;padding:6px;vertical-align:top;
text-align:left;font-size:13px}img{width:420px;display:block;margin-top:4px}
.w{color:#b35900;font-size:12px;margin-top:3px;max-width:420px}</style>
<h2>Cohort QC: check every model before running</h2>
<p>Click an image to open it at full size. Orange lines are warnings. To leave a patient out,
add its folder name to cohort_exclude.txt.</p><table>%s</table>""" % "".join(rows))
    return out


def step_run(root, a):
    book = Book(root)
    todo = []
    for c in patients(root, a.patients):
        for m in BUILT:
            try:
                vc = _model(c, m)
            except Exception:
                continue
            if not os.path.exists(os.path.join(vc["out_dir"], vc["job"] + ".inp")):
                print("  %s %s: not built - run `prepare` first" % (os.path.basename(c), m))
                continue
            st = _sta_state(vc["out_dir"], vc["job"])
            if st == "failed" and not a.retry_failed:
                print("  %s %s: failed before - skipped (use --retry-failed after a fix)"
                      % (os.path.basename(c), m))
            if st in ("done", "running") or (st == "failed" and not a.retry_failed):
                continue
            todo.append((c, m, vc))
    print("%d Abaqus jobs to run with %d CPUs" % (len(todo), a.cpus))
    for i, (c, m, vc) in enumerate(todo, 1):
        print("\n=== %d/%d  %s  model %s ===" % (i, len(todo), os.path.basename(c), m))
        _, err = _py("pfj", ["run", _dir(c, m), "--cpus", str(a.cpus)])
        st = _sta_state(vc["out_dir"], vc["job"])
        book.add(c, "run " + m, st == "done", "" if st == "done" else
                 "%s  (see %s.msg / .sta)" % (_sta_error(vc["out_dir"], vc["job"]) or err,
                                              os.path.join(vc["out_dir"], vc["job"])))


def step_extract(root, a):
    book = Book(root)
    for c in patients(root, a.patients):
        for m in BUILT:
            try:
                vc = _model(c, m)
            except Exception:
                continue
            if _sta_state(vc["out_dir"], vc["job"]) != "done":
                continue
            out = os.path.join(vc["out_dir"], "OUT")
            if _csvs_current(vc) and not a.redo:
                continue
            ok, err = _py("pfj", ["post", _dir(c, m)])
            book.add(c, "csv " + m, ok and _has_csvs(out), err)
        hb = _hb(c)
        if hb["odb"]:
            out = _hb_out(c, hb)
            if not _has_csvs(out) or a.redo:
                ok, err = _py("pfj", ["post", _dir(c, "A"), "--odb", hb["odb"]])
                book.add(c, "csv A", ok and _has_csvs(out), err)


PAIRS = [("B", "A"), ("C", "A"), ("D", "A"), ("C", "B"), ("D", "B"), ("D", "C")]
PAIR_COLOR = {"B vs A": "#257de0", "C vs A": "#f47230", "D vs A": "#00b894",
              "C vs B": "#6a4ce2", "D vs B": "#f2a600", "D vs C": "#e0457b"}
PAIR_NICE = {"B vs A": "B vs A\n(pipeline error)", "C vs A": "C vs A\n(no hand edits)",
             "D vs A": "D vs A\n(no MRI points)", "C vs B": "C vs B\n(hand edits only)",
             "D vs B": "D vs B", "D vs C": "D vs C\n(MRI vs no MRI)"}


def step_compare(root, a):
    """For each patient: B, C, D against A (compare_ABCD\\vs_A), C, D against B (vs_B) and D
    against C (vs_C). All with the same femur axes (those of B = those of A)."""
    import json
    from . import compare
    book = Book(root)
    lab = labels(root)
    for c in patients(root, a.patients):
        csvs, meta = {}, None
        hb = _hb(c)
        if hb["odb"] and _has_csvs(_hb_out(c, hb)):
            csvs["A"] = _hb_out(c, hb)
        for m in BUILT:
            try:
                vc = _model(c, m)
            except Exception:
                continue
            if _csvs_current(vc):
                csvs[m] = os.path.join(vc["out_dir"], "OUT")
                p = os.path.join(vc["out_dir"], "pfj_meta.json")
                if meta is None and os.path.exists(p):     # B first: the femur axes of A
                    meta = json.load(open(p))
        # old comparisons go: a model that was rebuilt and has not run again must not stay in
        shutil.rmtree(os.path.join(c, CMP), ignore_errors=True)
        if meta is None:
            print("  %s: nothing to compare yet" % os.path.basename(c))
            continue
        for ref in ("A", "B", "C"):
            others = [m for m, r in PAIRS if r == ref and m in csvs]
            if ref not in csvs or not others:
                continue
            try:
                compare.compare_many([(ref, csvs[ref])] + [(m, csvs[m]) for m in others],
                                     meta["side"], lab[os.path.basename(c)],
                                     os.path.join(c, CMP, "vs_" + ref),
                                     femur_axes=meta["femur_axes"],
                                     make_figures=not a.no_figures)
                book.add(c, "compare vs " + ref, True, ",".join(others))
            except Exception as e:
                book.add(c, "compare vs " + ref, False, str(e))
    summary(root)


# --------------------------------------------------------------------------- cohort summary
def _read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def _f(x):
    try:
        v = float(x)
        return v if v == v else None
    except (TypeError, ValueError):
        return None


MAIN = [("patella", "force"), ("patella", "area"), ("patella", "mean_press"),
        ("patella", "max_press"), ("femur", "area"), ("femur", "mean_press")]


def summary(root):
    import numpy as np
    out = os.path.join(root, OUT)
    os.makedirs(out, exist_ok=True)
    errs, summ = [], []
    lab = labels(root)
    for c in patients(root, quiet=True):
        l = lab[os.path.basename(c)]
        for ref in ("A", "B", "C"):
            d = os.path.join(c, CMP, "vs_" + ref)
            for name, dest in (("compare_errors_%s.csv", errs), ("compare_summary_%s.csv", summ)):
                p = os.path.join(d, name % l)
                if os.path.exists(p):
                    for r in _read(p):
                        r["pair"] = "%s vs %s" % (r["model"], ref)
                        dest.append(r)
    if not errs:
        print("No per-patient comparisons yet (run `compare`).")
        return
    keys = ["pair"] + [k for k in errs[0] if k != "pair"]
    with open(os.path.join(out, "cohort_errors_all.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(errs)
    cols = [("error_of_0_90_mean", "signed"), ("mean_abs_error_over_rom", "abs"),
            ("max_abs_error_over_rom", "abs"), ("mean_abs_error_over_bands", "abs"),
            ("pearson_r", "r")]
    groups = {}
    for e in errs:
        groups.setdefault((e["pair"], e["region"], e["metric"], e["error_unit"]), []).append(e)
    order = ["%s vs %s" % p for p in PAIRS]
    with open(os.path.join(out, "cohort_summary.csv"), "w") as f:
        f.write("comparison,region,metric,error_unit,n_patients,quantity,median,q1,q3,min,max,"
                "worst_patient\n")
        for (pr, reg, met, unit), rows in sorted(groups.items(), key=lambda kv: (
                order.index(kv[0][0]), kv[0][1], kv[0][2])):
            for col, kind in cols:
                vals = [(_f(r.get(col)), r["patient"]) for r in rows]
                vals = [(v, p) for v, p in vals if v is not None]
                if not vals:
                    continue
                x = np.array([v for v, _ in vals])
                worst = vals[int(np.argmin(x) if kind == "r" else np.argmax(np.abs(x)))][1]
                q1, med, q3 = np.percentile(x, [25, 50, 75])
                f.write("%s,%s,%s,%s,%d,%s,%.4g,%.4g,%.4g,%.4g,%.4g,%s\n" % (
                    pr, reg, met, unit, len(x), col, med, q1, q3, x.min(), x.max(), worst))
    have = [p for p in order if any(k[0] == p for k in groups)]
    L = ["Cohort comparison (%d patients)" % len({e["patient"] for e in errs}),
         "  " + ";  ".join(NICE[m] for m in "ABCD"),
         "  X vs Y = difference of model X from model Y, in % of the value of Y",
         "  median [min, max] across patients", ""]
    for title, pairs in (("Against the hand-built model A", [p for p in have if p.endswith("A")]),
                         ("Between the automatic models", [p for p in have if not p.endswith("A")])):
        if not pairs:
            continue
        L += ["=" * 100, title, "=" * 100]
        for col, ctitle in (("error_of_0_90_mean", "Error of the 0-90 deg mean (%)"),
                            ("mean_abs_error_over_rom", "Mean absolute error over 0-90 deg (%)"),
                            ("pearson_r", "Correlation of the curves (r)")):
            L.append(ctitle)
            L.append("  %-22s" % "" + "".join("%-28s" % p for p in pairs))
            for reg, met in MAIN:
                cells = []
                for p in pairs:
                    x = [_f(r.get(col)) for r in groups.get((p, reg, met, "%"), [])]
                    x = np.array([v for v in x if v is not None])
                    cells.append("%-28s" % ("%.2f [%.2f, %.2f]" % (np.median(x), x.min(), x.max())
                                            if len(x) else "-"))
                L.append("  %-22s" % ("%s %s" % (reg, met)) + "".join(cells))
            L.append("")
    txt = "\n".join(L)
    open(os.path.join(out, "cohort_summary.txt"), "w").write(txt + "\n")
    print(txt)
    vs_a = [p for p in have if p.endswith("A")]
    between = [p for p in have if not p.endswith("A")]
    for pairs, name, title in ((vs_a, "cohort_errors_vs_A.png",
                                "Difference from the hand-built model A, one dot per patient"),
                               (between, "cohort_errors_between_auto.png",
                                "Differences between the automatic models, one dot per patient")):
        if pairs:
            _fig_errors(errs, pairs, os.path.join(out, name), title)
    if summ:
        for pairs, name in ((vs_a, "cohort_bland_altman_vs_A.png"),
                            (between, "cohort_bland_altman_between_auto.png")):
            if pairs:
                _fig_bland_altman(summ, pairs, os.path.join(out, name))
    print("Cohort tables and figures in %s" % out)


def _fig_errors(errs, pairs, path, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.5))
    for ax, (reg, met) in zip(axs.ravel(), MAIN):
        for k, pr in enumerate(pairs):
            v = np.array([x for x in (_f(e["error_of_0_90_mean"]) for e in errs
                                      if e["pair"] == pr and e["region"] == reg
                                      and e["metric"] == met) if x is not None])
            if not len(v):
                continue
            ax.boxplot(v, positions=[k], widths=0.5, showfliers=False,
                       medianprops=dict(color="#191919"), boxprops=dict(color="#8c959f"),
                       whiskerprops=dict(color="#8c959f"), capprops=dict(color="#8c959f"))
            jit = (np.arange(len(v)) - (len(v) - 1) / 2) * 0.04
            ax.scatter(k + jit, v, s=36, color=PAIR_COLOR[pr], edgecolor="white", linewidth=1.5,
                       zorder=3)
            ax.annotate("%.1f%%" % np.median(v), (k + 0.3, np.median(v)), fontsize=8.5,
                        color="#57606a", va="center")
        ax.axhline(0, color="#8c959f", lw=1)
        ax.set_xticks(range(len(pairs)))
        ax.set_xticklabels([PAIR_NICE[p] for p in pairs], fontsize=8.5)
        ax.set_title("%s %s" % (reg.capitalize(), met.replace("_press", " pressure")), fontsize=11)
        ax.set_ylabel("error of the 0-90° mean (%)", fontsize=8.5)
        ax.grid(axis="y", color="#eaeef2", lw=0.8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.suptitle(title, fontsize=13)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


def _fig_bland_altman(summ, pairs, path):
    """Bland-Altman of the 0-90 deg means: (X + Y)/2 vs X - Y."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    mets = [("patella", "area", "mm²"), ("patella", "mean_press", "MPa"),
            ("patella", "force", "N")]
    fig, axs = plt.subplots(len(pairs), len(mets), figsize=(13, 3.4 * len(pairs)), squeeze=False)
    for i, pr in enumerate(pairs):
        x_name, ref = pr.split(" vs ")
        for j, (reg, met, unit) in enumerate(mets):
            ax = axs[i, j]
            rows = [r for r in summ if r["pair"] == pr and r["region"] == reg and r["metric"] == met]
            a = np.array([_f(r.get("mean_" + ref)) for r in rows], float)
            b = np.array([_f(r["mean_model"]) for r in rows], float)
            ok = np.isfinite(a) & np.isfinite(b)
            if ok.sum() < 2:
                ax.set_axis_off()
                continue
            mean, d = (a[ok] + b[ok]) / 2, b[ok] - a[ok]
            bias, sd = d.mean(), d.std(ddof=1)
            ax.scatter(mean, d, s=36, color=PAIR_COLOR[pr], edgecolor="white", linewidth=1.5,
                       zorder=3)
            for y, ls, t in ((bias, "-", "bias %.3g" % bias), (bias + 1.96 * sd, "--", "+1.96 SD"),
                             (bias - 1.96 * sd, "--", "-1.96 SD")):
                ax.axhline(y, color="#57606a", lw=1, ls=ls)
                ax.annotate(t, (1.0, y), xycoords=("axes fraction", "data"), fontsize=8,
                            color="#57606a", ha="right", va="bottom")
            ax.axhline(0, color="#d0d7de", lw=0.8)
            ax.set_title("%s: %s %s" % (pr, reg, met.replace("_press", " pressure")), fontsize=10)
            ax.set_xlabel("mean of %s and %s (%s)" % (x_name, ref, unit), fontsize=8.5)
            ax.set_ylabel("%s − %s (%s)" % (x_name, ref, unit), fontsize=8.5)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=170)
    plt.close(fig)


# --------------------------------------------------------------------------- command line
def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m pfjpost.cohort", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["status", "prepare", "run", "extract", "compare", "summary",
                                     "all"])
    ap.add_argument("root", metavar="cohort_folder", help="folder with one folder per patient")
    ap.add_argument("--patients", nargs="+", help="only these patient folders (names)")
    ap.add_argument("--cpus", type=int, default=18, help="run: Abaqus CPUs (default 18)")
    ap.add_argument("--retry-failed", action="store_true", help="run: also re-run failed jobs")
    ap.add_argument("--redo", action="store_true",
                    help="prepare/extract: redo steps that are already done")
    ap.add_argument("--models", nargs="+", choices=["B", "C", "D"],
                    help="only these models (e.g. --models B: run, extract and compare only B "
                         "against A; compare then rewrites the comparisons with B only)")
    ap.add_argument("--no-figures", action="store_true",
                    help="compare: only tables for each patient (cohort figures are still made)")
    a = ap.parse_args(argv)
    if a.models:
        BUILT[:] = [m for m in ("B", "C", "D") if m in a.models]
    root = os.path.abspath(a.root.strip('"'))
    if not os.path.isdir(root):
        raise SystemExit("Not a folder: %s" % root)
    steps = {"status": [step_status], "prepare": [step_prepare], "run": [step_run],
             "extract": [step_extract], "compare": [step_compare],
             "summary": [lambda r, _: summary(r)],
             "all": [step_run, step_extract, step_compare]}[a.step]
    for s in steps:
        s(root, a)


if __name__ == "__main__":
    sys.exit(main())
