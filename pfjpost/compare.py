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
                                   absolute error over the 15-deg bands (+ worst band) and over
                                   0-90 deg degree by degree (+ where the max is), RMS, r
  compare_rom_<patient>.csv        every curve degree by degree with its difference from the
                                   reference
  compare_differences_<patient>.png  difference from the reference at every degree, all
                                   variables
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
PALETTE = ["#9a9a9a", "#257de0", "#f47230", "#00b894", "#6a4ce2", "#f2a600"]   # ref first
NAMED = {"HandMatch": "#257de0", "Auto": "#f47230", "AutoAuto": "#00b894",
         "AutoPoints": "#00b894"}


def colour(names, k):
    """Reference grey; known model names keep their colour in every figure."""
    if k == 0:
        return PALETTE[0]
    return NAMED.get(names[k], PALETTE[1 + (k - 1) % (len(PALETTE) - 1)])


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
                ca, cb = curves[reg, key][ref], curves[reg, key][n]
                okc = np.isfinite(ca) & np.isfinite(cb)
                if unit == "norm":
                    dc = np.abs(cb - ca)[okc]
                else:
                    ref_mean = np.nanmean(ca)
                    dc = 100 * np.abs(cb - ca)[okc] / ref_mean if ref_mean else np.array([])
                rom_mean = float(dc.mean()) if len(dc) else np.nan
                rom_max = float(dc.max()) if len(dc) else np.nan
                rom_at = float(GRID[okc][np.argmax(dc)]) if len(dc) else np.nan
                errs.append(dict(model=n, region=reg, metric=key, unit=unit,
                                 err_of_mean=mean_err, band_mean_abs=band_mean,
                                 band_max_abs=band_max, worst_band=worst, rms=st["rms"],
                                 r=st["r"], rom_mean=rom_mean, rom_max=rom_max,
                                 rom_at=rom_at))
            cs = cell_stats[n, reg]
            errs.append(dict(model=n, region=reg, metric="band_cell_pressure", unit="MPa",
                             err_of_mean=cs["pct"], band_mean_abs=np.nan, band_max_abs=np.nan,
                             worst_band="", rms=cs["rms"], r=cs["r"], rom_mean=np.nan,
                             rom_max=np.nan, rom_at=np.nan))
    with open(os.path.join(out_dir, "compare_errors_%s.csv" % patient), "w") as f:
        f.write("patient,model,region,metric,error_unit,error_of_0_90_mean,"
                "mean_abs_error_over_bands,max_abs_error_over_bands,worst_band,"
                "mean_abs_error_over_rom,max_abs_error_over_rom,max_rom_error_at_deg,rms_diff,"
                "pearson_r\n")
        for e in errs:
            f.write("%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n" % (
                patient, e["model"], e["region"], e["metric"],
                "norm (absolute)" if e["unit"] == "norm" else "%",
                _g(e["err_of_mean"]), _g(e["band_mean_abs"]), _g(e["band_max_abs"]),
                e["worst_band"], _g(e["rom_mean"]), _g(e["rom_max"]), _g(e["rom_at"]),
                _g(e["rms"]), _g(e["r"])))
    # all curves, degree by degree, with the difference from the reference
    with open(os.path.join(out_dir, "compare_rom_%s.csv" % patient), "w") as f:
        f.write("patient,region,metric,unit,flex_deg,model,value,%s_value,difference,"
                "difference_pct_of_%s_mean\n" % (ref, ref))
        for reg in ("patella", "femur"):
            for key, title, unit in METRICS:
                ca = curves[reg, key][ref]
                rm = np.nanmean(ca)
                for n in names[1:]:
                    cb = curves[reg, key][n]
                    for d, va, vb in zip(GRID, ca, cb):
                        diff = vb - va
                        pct = 100 * diff / rm if unit != "norm" and rm else np.nan
                        f.write("%s,%s,%s,%s,%g,%s,%s,%s,%s,%s\n" % (
                            patient, reg, key, unit, d, n, _g(vb), _g(va), _g(diff), _g(pct)))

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
             "error over the six 15-deg bands; 0-90 deg = mean / max absolute difference at every "
             "degree (magnitudes in % of the reference's 0-90 mean)")
    for n in names[1:]:
        L.append("  %s" % n)
        for reg in ("patella", "femur"):
            for e in [x for x in errs if x["model"] == n and x["region"] == reg
                      and x["metric"] != "band_cell_pressure"]:
                fmt = "%+.3f" if e["unit"] == "norm" else "%+.1f%%"
                fb = "%.3f" if e["unit"] == "norm" else "%.1f%%"
                L.append("    %-8s %-11s mean %9s | bands mean %7s, max %7s (%s) | 0-90 deg "
                         "mean %7s, max %7s (at %s deg) | r %s" % (
                    reg, e["metric"],
                    fmt % e["err_of_mean"] if np.isfinite(e["err_of_mean"]) else "-",
                    fb % e["band_mean_abs"] if np.isfinite(e["band_mean_abs"]) else "-",
                    fb % e["band_max_abs"] if np.isfinite(e["band_max_abs"]) else "-",
                    e["worst_band"],
                    fb % e["rom_mean"] if np.isfinite(e["rom_mean"]) else "-",
                    fb % e["rom_max"] if np.isfinite(e["rom_max"]) else "-",
                    "%.0f" % e["rom_at"] if np.isfinite(e["rom_at"]) else "-", rr(e["r"])))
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
        _plot_differences(curves, errs, patient, names,
                          os.path.join(out_dir, "compare_differences_%s.png" % patient))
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
                ax.plot(GRID, curves[reg, key][n], color=colour(names, k),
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
                       color=colour(names, m), label=n)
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


def _plot_differences(curves, errs, patient, names, path):
    """Difference from the reference at every degree of flexion, all variables."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ref = names[0]
    fig, axs = plt.subplots(2, len(METRICS), figsize=(3.3 * len(METRICS), 8.6), sharex=True)
    for i, reg in enumerate(("patella", "femur")):
        for j, (key, title, unit) in enumerate(METRICS):
            ax = axs[i, j]
            ca = curves[reg, key][ref]
            rm = np.nanmean(ca)
            for x in range(15, 90, 15):
                ax.axvline(x, color="#e6e6e6", lw=0.8, zorder=0)
            ax.axhline(0, color="#888888", lw=1, zorder=1)
            notes = []
            for k, n in enumerate(names[1:], start=1):
                d = curves[reg, key][n] - ca
                if unit != "norm":
                    d = 100 * d / rm if rm else d * np.nan
                ax.plot(GRID, d, color=colour(names, k), lw=1.6, zorder=2)
                e = next(x for x in errs if x["model"] == n and x["region"] == reg
                         and x["metric"] == key)
                f = "%.3f" if unit == "norm" else "%.1f%%"
                if np.isfinite(e["rom_mean"]):
                    notes.append("%s: mean %s, max %s at %.0f°" % (
                        n, f % e["rom_mean"], f % e["rom_max"], e["rom_at"]))
            ax.set_xlim(0, 90)
            ax.set_xticks(range(0, 91, 15))
            ax.tick_params(labelsize=7.5)
            ax.grid(axis="y", color="#eeeeee", zorder=0)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            short = title.split(" (")[0]
            ax.set_title("%s – %s" % (reg.capitalize(), short), fontsize=9.5, loc="left")
            ax.set_ylabel("difference (0–1)" if unit == "norm" else "%% of %s mean" % ref,
                          fontsize=8)
            ax.text(0.5, -0.13 if i == 0 else -0.24, "\n".join(notes), transform=ax.transAxes,
                    ha="center", va="top", fontsize=7, linespacing=1.35)
    for ax in axs[-1]:
        ax.set_xlabel("Flexion (deg)", fontsize=8)
    handles = [plt.Line2D([], [], color=colour(names, k), lw=2) for k in range(1, len(names))]
    fig.legend(handles, names[1:], loc="upper center", ncol=len(names) - 1, frameon=False,
               bbox_to_anchor=(0.5, 0.955), fontsize=10)
    fig.suptitle("%s: difference from the %s model at every degree of flexion" % (patient, ref),
                 fontsize=12.5, y=0.995)
    fig.text(0.5, 0.005, "Force, area, pressures: difference in %% of the %s model's 0–90° mean. "
             "CoP: difference on the 0–1 grid scale. Mean / max = absolute difference over "
             "0–90°." % ref, ha="center", fontsize=8.5, color="#666666")
    fig.tight_layout(rect=(0, 0.05, 1, 0.92), h_pad=6.5)
    fig.savefig(path, dpi=170)
    plt.close(fig)

