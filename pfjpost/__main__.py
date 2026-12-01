"""Command line:  python -m pfjpost <command> ...

  figures  "<patient folder path>"   tables (CSV) + GIF + 15-degree window figures of the
           models of a patient run with PFJ-FEA (reads pfj_out/<variant>/OUT)
  compare  "<patient folder path>" --reference "<CSV folder>"
           one or more PFJ-FEA models vs a reference model (e.g. built by hand)
  report   "NoTTO=<CSV folder>" ["TTO=<CSV folder>"] --side L|R
           tables + figures from any folders of extraction CSVs
  matchmanual  "<patient folder path>" --manual "<hand-built Job-####.inp>"
           validation: writes the PFJ-FEA variant HandMatch = the hand-built model's choices
           (needs PFJ-FEA next to this repository, see docs/VALIDATION_HANDBUILT.md)

Options
  --variants NoTTO,TTO      which PFJ-FEA variants (default: NoTTO)
  --patient P01             patient label on figures/tables (default: P-<id>)
  --group Control           group label on the figures
  --add "Name=<folder>"     compare: extra model from another folder (repeatable)
"""
import argparse
import glob
import json
import os
import sys

from . import compare, results


def _has_csvs(folder):
    return bool(glob.glob(os.path.join(folder, "peak_track*.csv")))


def _variant(patient_dir, name):
    out = os.path.join(patient_dir, "pfj_out", name)
    csv = os.path.join(out, "OUT")
    meta_p = os.path.join(out, "pfj_meta.json")
    if not _has_csvs(csv):
        raise SystemExit("No extraction CSVs in %s - run  python -m pfj post  (PFJ-FEA) first"
                         % csv)
    if not os.path.exists(meta_p):
        raise SystemExit("%s not found (written by PFJ-FEA build)" % meta_p)
    return csv, json.load(open(meta_p))


def _label(a, meta):
    return a.patient or "P-%s" % meta.get("id", "")


def _csv_folder(folder):
    folder = os.path.abspath(folder)
    for c in (folder, os.path.join(folder, "OUT"),
              os.path.join(folder, "pfj_out", "NoTTO", "OUT")):
        if _has_csvs(c):
            return c
    raise SystemExit("No extraction CSVs (peak_track*.csv) in %s" % folder)


def cmd_figures(a):
    names = [v.strip() for v in (a.variants or "NoTTO").split(",") if v.strip()]
    folders, meta = {}, None
    for n in names:
        folders[n], m = _variant(a.target[0], n)
        meta = meta or m
    sub = "results" if set(names) <= {"NoTTO", "TTO"} and "NoTTO" in names \
        else "results_" + "_".join(names)
    out = a.out or os.path.join(a.target[0], "pfj_out", sub)
    print("Results -> %s" % out)
    results.analyse(folders, meta["side"], _label(a, meta), out, femur_axes=meta["femur_axes"],
                    pf_cutoff_mm=a.pf_cutoff, make_figures=not a.no_figures, group=a.group or "")


def cmd_compare(a):
    if not a.reference:
        raise SystemExit('compare needs --reference "<CSV folder of the reference model>" '
                         '(e.g. made with  python -m pfj post <patient> --odb <hand-built .odb>)')
    names = [v.strip() for v in (a.variants or "NoTTO").split(",") if v.strip()]
    models, meta = [], None
    for n in names:
        csv, m = _variant(a.target[0], n)
        meta = meta or m
        models.append(("Auto" if n == "NoTTO" else n, csv))
    for item in a.add or []:
        if "=" not in item:
            raise SystemExit('--add needs  Name=<folder>')
        n, _, f = item.partition("=")
        models.append((n.strip(), _csv_folder(f.strip().strip('"'))))
    ref = (a.reference_name or "Manual", _csv_folder(a.reference))
    out = a.out or os.path.join(a.target[0], "pfj_out", "compare",
                                "_".join(n for n, _ in models))
    compare.compare_many([ref] + models, meta["side"], _label(a, meta), out,
                         femur_axes=meta["femur_axes"], pf_cutoff_mm=a.pf_cutoff,
                         group=a.group or "", make_figures=not a.no_figures)


def cmd_report(a):
    folders = {}
    for item in a.target:
        name, _, path = item.partition("=") if "=" in item else ("NoTTO", "", item)
        folders[name] = _csv_folder(path)
    if not a.side:
        raise SystemExit("report needs --side L or R")
    out = a.out or os.path.join(list(folders.values())[0], "results")
    axes = None
    if a.meta:
        axes = json.load(open(a.meta))["femur_axes"]
    results.analyse(folders, a.side.upper(), a.patient or "P", out, femur_axes=axes,
                    pf_cutoff_mm=a.pf_cutoff, make_figures=not a.no_figures, group=a.group or "",
                    patella_flip={"auto": "auto", "yes": True, "no": False}[a.patella_flip])


def cmd_matchmanual(a):
    from . import match_manual
    from .pfj_link import pfj
    if not a.manual or not a.manual.lower().endswith(".inp"):
        raise SystemExit('matchmanual needs --manual "<hand-built Job-####.inp>"')
    cfg = pfj("config").load_case(a.target[0])
    var, rep, _ = match_manual.match(cfg, a.manual)
    print("Hand-built job %s compared with patient %s:" % (a.manual, cfg["id"]))
    for line in rep:
        print("  " + line)
    name = a.variant_name or "HandMatch"
    path = match_manual.write_variant(cfg["case_dir"], name, var)
    print("\nVariant %s written in %s" % (name, path))
    print('Next, in PFJ-FEA:  python -m pfj all "%s" --variants %s' % (a.target[0], name))


def _fix_variants(a, pos_name):
    """--variants takes one or more words: "NoTTO,HandMatch", "NoTTO, HandMatch" and
    "NoTTO HandMatch" all work. Words that look like paths go back to the positional list."""
    if not a.variants:
        return
    names, paths = [], []
    for w in a.variants:
        (paths if ("\\" in w or "/" in w or ":" in w) else names).append(w)
    getattr(a, pos_name).extend(paths)
    a.variants = ",".join(x.strip() for w in names for x in w.split(",") if x.strip()) or None


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m pfjpost", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["figures", "compare", "report", "matchmanual"])
    ap.add_argument("target", nargs="*",
                    help='"<patient folder path>" (figures, compare) or [NAME=]<CSV folder> (report)')
    ap.add_argument("--variants", nargs="+", help="e.g. NoTTO,TTO (spaces after the commas are fine)")
    ap.add_argument("--patient", help="patient label (default P-<id>)")
    ap.add_argument("--group", help="group label on the figures")
    ap.add_argument("--out", help="output folder")
    ap.add_argument("--reference", help="compare: CSV folder of the reference model")
    ap.add_argument("--reference-name", help="compare: label of the reference (default Manual)")
    ap.add_argument("--add", action="append", help='compare: extra model "Name=<folder>"')
    ap.add_argument("--side", choices=["L", "R", "l", "r"], help="report: knee side")
    ap.add_argument("--meta", help="report: pfj_meta.json with the femur axes (optional)")
    ap.add_argument("--pf-cutoff", type=float, default=5.0,
                    help="femur facets within this distance (mm) of the patella contact count "
                         "as patellofemoral contact (default 5)")
    ap.add_argument("--patella-flip", choices=["auto", "yes", "no"], default="auto",
                    help="report: CSVs from old configurations may have mirrored patella columns")
    ap.add_argument("--no-figures", action="store_true", help="only the tables")
    ap.add_argument("--manual", help="matchmanual: the hand-built Job-####.inp")
    ap.add_argument("--variant-name", help="matchmanual: variant name (default HandMatch)")
    a = ap.parse_args(argv)
    _fix_variants(a, "target")
    if not getattr(a, "target"):
        ap.error("give the patient folder path (in quotes)")
    {"figures": cmd_figures, "compare": cmd_compare, "report": cmd_report,
     "matchmanual": cmd_matchmanual}[a.command](a)


if __name__ == "__main__":
    sys.exit(main())
