"""Compare models of the same knee: a reference (normally the hand-built model) and one or
more others (e.g. automatic, HandMatch, AutoPoints).

Both models go through exactly the same result definitions (results.py), with the same
femur axes and the same colour scale, so every difference comes from the models and not
from the post-processing.

Outputs (in out_dir):
  compare_curves_<patient>.png     curves vs flexion, patella and femur, both models
  compare_bands_<patient>.png      15-degree band values side by side
  compare_bands_<patient>.csv      band values: manual, auto, difference, % difference
  compare_cells_<patient>.csv      band x 3x3 cell pressures of both models
  compare_summary_<patient>.csv    per metric: means, mean difference, RMS difference, r
  compare_errors_<patient>.csv     per model and metric: error of the 0-90 mean, mean and max
                                   absolute error over the 15-deg bands (+ worst band), RMS, r
  compare_<patient>.txt            the same summary as readable text
  + the usual tables / GIFs / window figures of both models (same colour scale)
"""
import os

import numpy as np

from . import results

METRICS = [("force", "Contact force", "N"), ("area", "Contact area", "mm2"),
           ("mean_press", "Mean pressure", "MPa"), ("p95", "p95 pressure", "MPa"),
           ("max_press", "Max pressure", "MPa"),
           ("cop_pd_s", "CoP proximal-distal (0 distal, 1 proximal)", "norm"),
           ("cop_ml_s", "CoP medial-lateral (0 medial, 1 lateral)", "norm")]
BAND_METRICS = [("force", "N"), ("area", "mm2"), ("mean_press", "MPa"), ("p95", "MPa"),
                ("max_press", "MPa"), ("cop_pd", "norm"), ("cop_ml", "norm")]
GRID = np.arange(0.0, 90.01, 1.0)
COL_A, COL_B = "#8a8a8a", "#d9734b"
PALETTE = ["#8a8a8a", "#d9734b", "#2b6cb0", "#2f9e44", "#9c36b5", "#e8a33d"]   # ref first


def _on_grid(flex, v):
    """Values at 0,1,...,90 degrees (linear interpolation, NaN where there is no contact)."""
    flex, v = np.asarray(flex, float), np.asarray(v, float)
    o = np.argsort(flex, kind="stable")
    flex, v = flex[o], v[o]
    out = np.full(len(GRID), np.nan)
    ok = np.isfinite(v)
    if ok.sum() < 2:
        return out
    inside = (GRID >= flex[ok].min()) & (GRID <= flex[ok].max())
    out[inside] = np.interp(GRID[inside], flex[ok], v[ok])
    # no interpolation across gaps without contact
    nearest = np.abs(flex[:, None] - GRID[None, :]).argmin(0)
    out[~ok[nearest]] = np.nan
    return out


def _stats(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 3:
        return dict(mean_a=np.nan, mean_b=np.nan, diff=np.nan, pct=np.nan, rms=np.nan, r=np.nan,
                    n=int(ok.sum()))
    a, b = a[ok], b[ok]
    ma, mb = a.mean(), b.mean()
    r = np.corrcoef(a, b)[0, 1] if a.std() > 0 and b.std() > 0 else np.nan
    return dict(mean_a=ma, mean_b=mb, diff=mb - ma, pct=100 * (mb - ma) / ma if ma else np.nan,
                rms=float(np.sqrt(((b - a) ** 2).mean())), r=r, n=int(ok.sum()))


def _g(x):
    return "" if x is None or not np.isfinite(x) else "%.6g" % x


def compare(folder_a, folder_b, side, patient, out_dir, femur_axes=None, pf_cutoff_mm=5.0,
            names=("Manual", "Auto"), group="", make_figures=True):
    """Two models (kept for compatibility)."""
    return compare_many([(names[0], folder_a), (names[1], folder_b)], side, patient, out_dir,
                        femur_axes, pf_cutoff_mm, group, make_figures)


def compare_many(models_in, side, patient, out_dir, femur_axes=None, pf_cutoff_mm=5.0,
                 group="", make_figures=True):
    """models_in: [(name, CSV folder), ...]; the first is the reference."""
    names = [n for n, _ in models_in]
    ref = names[0]
    os.makedirs(out_dir, exist_ok=True)
    models = results.analyse(dict(models_in), side, patient, out_dir, femur_axes=femur_axes,
                             pf_cutoff_mm=pf_cutoff_mm, make_figures=make_figures, group=group)
    A = models[ref]

    curves, summary, band_rows, cell_rows, cell_stats = {}, [], [], [], {}
    for reg in ("patella", "femur"):
        for key, title, unit in METRICS:
            curves[reg, key] = {n: _on_grid(models[n].flex, models[n].metrics[reg][key])
                                for n in names}
    for n in names[1:]:
        B = models[n]
        for reg in ("patella", "femur"):
            for key, title, unit in METRICS:
                st = _stats(curves[reg, key][ref], curves[reg, key][n])
                st.update(model=n, region=reg, metric=key, unit=unit, title=title)
                summary.append(st)
            pairs = []
            for ba, bb in zip(A.bands[reg], B.bands[reg]):
                bname = "%d-%d" % (ba["lo"], ba["hi"])
                for key, unit in BAND_METRICS:
                    a, b = ba[key], bb[key]
                    band_rows.append((n, reg, bname, key, unit, a, b, b - a,
                                      100 * (b - a) / a if a and np.isfinite(a) else np.nan))
                for r in range(3):
                    for c in range(3):
                        x, y = ba["cell_press"][r, c], bb["cell_press"][r, c]
                        cell_rows.append((n, reg, bname, r, c, results.ROWS[r], results.COLS[c],
                                          x, y))
                        pairs.append((x, y))
            pairs = np.array(pairs, float)
            hot = (pairs[:, 0] > results.EMPTY) | (pairs[:, 1] > results.EMPTY)
            cs = _stats(pairs[hot, 0], pairs[hot, 1])
            cs["agree_contact"] = float(np.mean((pairs[:, 0] > results.EMPTY)
                                                == (pairs[:, 1] > results.EMPTY)))
            cell_stats[n, reg] = cs

    # ---------------------------------------------------------------- files
    with open(os.path.join(out_dir, "compare_bands_%s.csv" % patient), "w") as f:
        f.write("patient,model,region,band,metric,unit,%s,model_value,diff_model_minus_%s,"
                "pct_diff\n" % (ref, ref))
        for row in band_rows:
            f.write("%s,%s,%s,%s,%s,%s,%s\n" % ((patient,) + row[:5]
                                                + (",".join(_g(x) for x in row[5:]),)))
    with open(os.path.join(out_dir, "compare_cells_%s.csv" % patient), "w") as f:
        f.write("patient,model,region,band,row,col,row_name,col_name,press_%s_MPa,"
                "press_model_MPa,diff_MPa\n" % ref)
        for row in cell_rows:
            f.write("%s,%s,%s,%s,%d,%d,%s,%s,%s,%s,%s\n" % ((patient,) + row[:7] + (
                _g(row[7]), _g(row[8]), _g(row[8] - row[7]))))
    with open(os.path.join(out_dir, "compare_summary_%s.csv" % patient), "w") as f:
        f.write("patient,model,region,metric,unit,n_angles,mean_%s,mean_model,mean_diff,pct_diff,"
                "rms_diff,pearson_r\n" % ref)
        for st in summary:
            f.write("%s,%s,%s,%s,%s,%d,%s\n" % (patient, st["model"], st["region"], st["metric"],
                                                st["unit"], st["n"], ",".join(
                                                    _g(st[k]) for k in ("mean_a", "mean_b", "diff",
                                                                        "pct", "rms", "r"))))
        for (n, reg), st in cell_stats.items():
            f.write("%s,%s,%s,band_cell_pressure,MPa,%d,%s\n" % (
                patient, n, reg, st["n"], ",".join(_g(st[k]) for k in ("mean_a", "mean_b", "diff",
                                                                         "pct", "rms", "r"))))

    # ---------------------------------------------------------------- error table
    errs = []
    for n in names[1:]:
        for reg in ("patella", "femur"):
            for key, title, unit in METRICS:
                st = next(x for x in summary if x["model"] == n and x["region"] == reg
                          and x["metric"] == key)
                bkey = key[:-2] if key.endswith("_s") else key
                br = [r for r in band_rows if r[0] == n and r[1] == reg and r[3] == bkey]
                a = np.array([r[5] for r in br], float)
                b = np.array([r[6] for r in br], float)
                ok = np.isfinite(a) & np.isfinite(b)
                if unit == "norm":                       # positions: absolute error
                    e = np.abs(b - a)[ok]
                    band_mean = float(e.mean()) if len(e) else np.nan
                    band_max = float(e.max()) if len(e) else np.nan
                    mean_err = st["diff"]
                else:                                    # magnitudes: % error
                    ok &= np.abs(a) > 1e-9
                    e = 100 * np.abs(b - a)[ok] / np.abs(a[ok])
                    band_mean = float(e.mean()) if len(e) else np.nan
                    band_max = float(e.max()) if len(e) else np.nan
                    mean_err = st["pct"]
                worst = br[int(np.argmax(np.where(ok, np.abs(b - a), -1)))][2] if ok.any() else ""
                errs.append(dict(model=n, region=reg, metric=key, unit=unit,
                                 err_of_mean=mean_err, band_mean_abs=band_mean,
                                 band_max_abs=band_max, worst_band=worst, rms=st["rms"],
                                 r=st["r"]))
            cs = cell_stats[n, reg]
            errs.append(dict(model=n, region=reg, metric="band_cell_pressure", unit="MPa",
                             err_of_mean=cs["pct"], band_mean_abs=np.nan, band_max_abs=np.nan,
                             worst_band="", rms=cs["rms"], r=cs["r"]))
    with open(os.path.join(out_dir, "compare_errors_%s.csv" % patient), "w") as f:
        f.write("patient,model,region,metric,error_unit,error_of_0_90_mean,"
                "mean_abs_error_over_bands,max_abs_error_over_bands,worst_band,rms_diff,"
                "pearson_r\n")
        for e in errs:
            f.write("%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n" % (
                patient, e["model"], e["region"], e["metric"],
                "norm (absolute)" if e["unit"] == "norm" else "%",
                _g(e["err_of_mean"]), _g(e["band_mean_abs"]), _g(e["band_max_abs"]),
                e["worst_band"], _g(e["rms"]), _g(e["r"])))

    pct = lambda v: "" if not np.isfinite(v) else "%+.1f%%" % v
    rr = lambda v: "" if not np.isfinite(v) else "%.3f" % v
    L = ["PFJ-FEA comparison - %s   (reference: %s; knee %s)" % (patient, ref, side), "=" * 78,
         "Curves compared at every degree 0-90 (interpolated). Values: mean over 0-90 deg;",
         "for the other models: % difference from the reference and correlation r.", ""]
    for reg in ("patella", "femur"):
        L.append(reg.upper())
        L.append("  %-12s %10s" % ("metric", ref[:10]) + "".join(" %22s" % n[:22] for n in names[1:]))
        for key, title, unit in METRICS:
            line = "  %-12s %10s" % (key, _g(np.nanmean(curves[reg, key][ref])))
            for n in names[1:]:
                st = next(x for x in summary if x["model"] == n and x["region"] == reg
                          and x["metric"] == key)
                diff = pct(st["pct"]) if unit != "norm" else ("%+.3f" % st["diff"]
                                                             if np.isfinite(st["diff"]) else "")
                line += " %22s" % ("%s %s r=%s" % (_g(st["mean_b"]), diff, rr(st["r"])))
            L.append(line + "  " + unit)
        line = "  %-23s" % "band cells r / same"
        for n in names[1:]:
            cs = cell_stats[n, reg]
            line += " %22s" % ("r=%s  %.0f%%" % (rr(cs["r"]), 100 * cs["agree_contact"]))
        L.append(line)
        L.append("")
    L.append("ERRORS vs %s  (magnitudes in %%, CoP positions as absolute difference 0-1)" % ref)
    L.append("  error of mean = difference of the 0-90 deg mean; bands = mean / max absolute "
             "error over the six 15-deg bands")
    for n in names[1:]:
        L.append("  %s" % n)
        for reg in ("patella", "femur"):
            for e in [x for x in errs if x["model"] == n and x["region"] == reg
                      and x["metric"] != "band_cell_pressure"]:
                fmt = "%+.3f" if e["unit"] == "norm" else "%+.1f%%"
                fb = "%.3f" if e["unit"] == "norm" else "%.1f%%"
                L.append("    %-8s %-11s mean %9s | bands mean %7s, max %7s (%s) | r %s" % (
                    reg, e["metric"],
                    fmt % e["err_of_mean"] if np.isfinite(e["err_of_mean"]) else "-",
                    fb % e["band_mean_abs"] if np.isfinite(e["band_mean_abs"]) else "-",
                    fb % e["band_max_abs"] if np.isfinite(e["band_max_abs"]) else "-",
                    e["worst_band"], rr(e["r"])))
    L.append("")
    L.append("Flexion range: " + "; ".join("%s %.1f-%.1f deg" % (n, models[n].flex.min(),
                                                                 models[n].flex.max())
                                           for n in names))
    for n in names:
        r, flip = models[n].patella_ml_check
        if flip:
            L.append("NOTE: %s patella medial/lateral columns were mirrored in its CSVs and were "
                     "flipped (patella-femur CoP correlation %.2f)." % (n, r))
    txt = "\n".join(L)
    with open(os.path.join(out_dir, "compare_%s.txt" % patient), "w") as f:
        f.write(txt + "\n")
    print(txt)
    if make_figures:
        _plot_curves(curves, patient, names, side,
                     os.path.join(out_dir, "compare_curves_%s.png" % patient))
        _plot_bands(models, patient, names, os.path.join(out_dir, "compare_bands_%s.png" % patient))
    print("  comparison -> %s" % out_dir)
    return summary


def _plot_curves(curves, patient, names, side, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(len(METRICS), 2, figsize=(9.5, 2.0 * len(METRICS)), sharex=True)
    for j, reg in enumerate(("patella", "femur")):
        for i, (key, title, unit) in enumerate(METRICS):
            ax = axs[i, j]
            for k, n in enumerate(names):
                ax.plot(GRID, curves[reg, key][n], color=PALETTE[k % len(PALETTE)],
                        lw=2.2 if k == 0 else 1.3, label=n, zorder=1 if k == 0 else 2)
            ax.set_title("%s - %s" % (reg.capitalize(), title), fontsize=8.5, loc="left")
            ax.set_ylabel(unit, fontsize=8)
            ax.tick_params(labelsize=7.5)
            ax.grid(alpha=0.3, lw=0.5)
            for x in range(15, 90, 15):
                ax.axvline(x, color="#cccccc", lw=0.5, zorder=0)
            if key.startswith("cop"):
                ax.set_ylim(0, 1)
    for ax in axs[-1]:
        ax.set_xlabel("Flexion (deg)", fontsize=8)
        ax.set_xlim(0, 90)
    axs[0, 0].legend(fontsize=8, frameon=False)
    fig.suptitle("%s (knee %s): %s" % (patient, side, " vs ".join(names)), fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def _plot_bands(models, patient, names, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    keys = [("force", "Force (N)"), ("area", "Area (mm2)"), ("mean_press", "Mean pressure (MPa)"),
            ("p95", "p95 (MPa)")]
    fig, axs = plt.subplots(2, len(keys), figsize=(13 + 1.0 * max(0, len(names) - 2), 5.6))
    ref = models[names[0]]
    labels = ["%d-%d" % (b["lo"], b["hi"]) for b in ref.bands["patella"]]
    x = np.arange(len(labels))
    w = 0.8 / len(names)
    for i, reg in enumerate(("patella", "femur")):
        for j, (k, t) in enumerate(keys):
            ax = axs[i, j]
            for m, n in enumerate(names):
                ax.bar(x - 0.4 + w * (m + 0.5), [b[k] for b in models[n].bands[reg]], w,
                       color=PALETTE[m % len(PALETTE)], label=n)
            ax.set_xticks(x)
            ax.set_xticklabels(labels, fontsize=7.5)
            ax.tick_params(axis="y", labelsize=7.5)
            ax.set_title("%s - %s" % (reg.capitalize(), t), fontsize=9, loc="left")
            ax.grid(axis="y", alpha=0.3, lw=0.5)
    axs[0, 0].legend(fontsize=8, frameon=False)
    fig.suptitle("%s: 15-degree bands, %s" % (patient, " vs ".join(names)), fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path, dpi=150)
    plt.close(fig)
