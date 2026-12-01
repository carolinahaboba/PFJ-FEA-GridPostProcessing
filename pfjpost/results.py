"""Results: tables for statistics + the GIF and 15-degree window figures.

Input: the CSVs written by the Abaqus extraction scripts (abaqus/post) for one model:
  grid_geometry*.csv, patella_contact_raw*.csv, femur_contact_raw*.csv,
  femur_geom_xyz*.csv, peak_track*.csv
Definitions:
  facet pressure   mean nodal CPRESS of the facet corners; in contact if > 0
  force            sum(p*A) of contacting facets (N);  area = sum(A) (mm2)
  mean pressure    force / area
  p95              pressure exceeded only by the hottest 5% of the contact area
  CoP              pressure*area weighted centre of the contact
  top-5% centre    area-weighted centre of the hottest facets that make up 5% of the area
  smoothing        markers averaged over 5 consecutive frames (centred)
  shares           cell-row / cell-column force divided by the total force
  band cell value  mean of the frame cell pressure over the band frames where the cell is in
                   contact; band area = sum of those mean cell areas; force = mean over all
                   band frames; mean pressure / p95 = mean over band frames with contact
Grids (3x3): patella from extract_grid_pressure.py (row 0 distal .. 2 proximal,
col 0 medial .. 2 lateral). Femur trochlea: the anterior femoral cartilage from its proximal
edge down to the top of the intercondylar notch (the condyles below are not in the grid);
rows = thirds of the angle around the femur medio-lateral axis (centre = circle fit of the
patellofemoral contact path), cols = thirds of the medio-lateral width of the trochlea body.
Same row/col convention as the patella. Femur totals (force, area, p95, CoP) still use all
femoral contact with the patella (within `pf_cutoff_mm` of the patella patch); cells and
shares only the part on the trochlea; grid_force_frac = share of the force on the trochlea.
"""
import csv
import glob
import json
import os
import warnings

import numpy as np

ROWS = ("distal", "mid", "proximal")
COLS = ("medial", "central", "lateral")
BANDS = [(a, a + 15) for a in range(0, 90, 15)]
EMPTY = 0.1                                       # MPa, cells below are drawn empty


# --------------------------------------------------------------------------- reading
def _find(folder, stem):
    hits = sorted(glob.glob(os.path.join(folder, stem + "*.csv")))
    if not hits:
        raise FileNotFoundError("%s*.csv not found in %s" % (stem, folder))
    return hits[0]


def _read(path, cols):
    with open(path) as f:
        r = csv.DictReader(f)
        rows = list(r)
    out = {}
    for c, t in cols.items():
        out[c] = np.array([t(x[c]) for x in rows]) if rows else np.zeros(0, dtype=t)
    return out


class Model:
    """All result data of one model (one variant of one patient)."""

    def __init__(self, folder, side, femur_axes=None, pf_cutoff_mm=5.0, label=""):
        self.folder, self.side, self.label = folder, side.upper(), label
        pk = _read(_find(folder, "peak_track"), {"frame": int, "flex_angle": float})
        self.frames, self.flex = pk["frame"], pk["flex_angle"]
        g = _read(_find(folder, "grid_geometry"), {"facet": int, "pd_mm": float, "ml_mm": float,
                                                     "pd_norm": float, "ml_norm": float,
                                                     "row": int, "col": int, "area": float})
        o = np.argsort(g["facet"])
        self.pat = {k: v[o] for k, v in g.items()}
        pr = _read(_find(folder, "patella_contact_raw"), {"frame": int, "facet": int,
                                                          "pressure": float, "area": float})
        self.pat_raw = pr
        fg = _read(_find(folder, "femur_geom_xyz"), {"facet": int, "cx": float, "cy": float,
                                                     "cz": float, "area": float})
        o = np.argsort(fg["facet"])
        self.fem_xyz = np.column_stack([fg["cx"][o], fg["cy"][o], fg["cz"][o]])
        self.fem_area = fg["area"][o]
        fr = _read(_find(folder, "femur_contact_raw"), {"frame": int, "facet": int,
                                                        "pressure": float, "area": float,
                                                        "dist_patella_mm": float})
        keep = fr["dist_patella_mm"] < pf_cutoff_mm
        self.fem_raw = {k: v[keep] for k, v in fr.items()}
        self.pf_cutoff = pf_cutoff_mm
        self._femur_grid(femur_axes)

    # ------------------------------------------------------------------ femur grid
    def _femur_grid(self, axes, notch_gap=4.0, bin_deg=2.0):
        """Trochlea grid. The trochlea is the anterior femoral cartilage from its proximal edge
        down to the top of the intercondylar notch (below it the cartilage splits into the two
        condyles, which are not part of the grid).
          angle theta around the femur medio-lateral axis (centre = circle fit of the
            patellofemoral contact path): proximal = large theta, distal = small theta
          notch top = going up from the distal femur, the first angle at which the cartilage is
            no longer split by a gap > notch_gap mm in its central part
          rows = thirds of theta over the trochlea, cols = thirds of the medio-lateral width of
            its main body (upper two thirds)."""
        if axes is None:                          # scan (LPS) axes: x = patient right
            axes = {"x": [-1.0, 0, 0], "y": [0, -1.0, 0], "z": [0, 0, 1.0]}
        x, y, z = (np.asarray(axes[k], float) for k in "xyz")
        self.fx, self.fy, self.fz = x, y, z
        self.lateral = x if self.side == "R" else -x          # x points to patient right
        contact = np.unique(self.fem_raw["facet"])
        if len(contact) == 0:
            raise SystemExit("No femur-patella contact in the CSVs of %s (all CPRESS = 0). The "
                             "extraction read the wrong surface/instance or the model has no "
                             "contact output - see inspect_contacts." % self.folder)
        X = self.fem_xyz
        u, w = X @ y, X @ z
        A = np.column_stack([u[contact], w[contact], np.ones(len(contact))])
        sol = np.linalg.lstsq(A, -(u[contact] ** 2 + w[contact] ** 2), rcond=None)[0]
        cu, cw = -sol[0] / 2, -sol[1] / 2
        th = np.degrees(np.arctan2(w - cw, u - cu))           # 0 = anterior, +90 = proximal
        s = X @ self.lateral
        # notch top: scan theta upwards from the distal femur (-90 deg)
        front = (th > -135) & (th < 120)
        s_lo, s_hi = np.percentile(s[contact], [2, 98])
        mid_lo, mid_hi = s_lo + 0.2 * (s_hi - s_lo), s_lo + 0.8 * (s_hi - s_lo)
        # bins from the distal femur upwards: is the cartilage split in its central part?
        split = []
        for t0 in np.arange(-135.0, 90.0, bin_deg):
            m = front & (th >= t0) & (th < t0 + bin_deg)
            if m.sum() < 5:
                split.append((t0, None))
                continue
            ss = np.sort(s[m])
            gaps = np.diff(ss)
            cen = 0.5 * (ss[1:] + ss[:-1])
            inside = (cen > mid_lo) & (cen < mid_hi)
            split.append((t0, bool(inside.any() and gaps[inside].max() > notch_gap)))
        # the notch must start in the distal femur (theta < -60); its top is where that split
        # run ends (2 bins in a row not split). Gaps higher up (patchy proximal edge of the
        # cartilage, holes) are ignored.
        th_notch = None
        run = False
        clear = 0
        for t0, sp in split:
            if sp is None:
                continue
            if sp and (run or t0 < -60.0):
                run, clear = True, 0
                last = t0 + bin_deg
            elif run:
                clear += 1
                if clear >= 2:
                    th_notch = last
                    break
            elif t0 >= -60.0:
                break
        if th_notch is None:                                # no notch: the contact extent
            th_notch = th[contact].min()
            print("    note: intercondylar notch not visible in the cartilage; trochlea goes "
                  "down to the patella contact (%.0f deg)" % th_notch)
        tro = front & (th >= th_notch)
        # keep the piece connected to the patellofemoral contact (drops posterior bits)
        from scipy.sparse.csgraph import connected_components
        from scipy.spatial import cKDTree
        idx = np.nonzero(tro)[0]
        spacing = np.sqrt(np.median(self.fem_area))
        pairs = cKDTree(X[idx]).query_pairs(2.0 * spacing, output_type="ndarray")
        from scipy import sparse
        G = sparse.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])),
                              shape=(len(idx), len(idx)))
        _, lab = connected_components(G, directed=False)
        hit = np.isin(idx, contact)
        best = np.bincount(lab[hit]).argmax() if hit.any() else np.bincount(lab).argmax()
        region = idx[lab == best]
        self.fem_region = region
        self.fem_notch_deg = float(th_notch)
        t0, t1 = th[region].min(), th[region].max()
        # columns: thirds of the width of the main body of the trochlea (upper two thirds), so
        # a narrow lateral/medial tongue at the notch level does not shift the columns
        body = region[th[region] > t0 + (t1 - t0) / 3]
        s0, s1 = np.percentile(s[body], [0.5, 99.5])
        self.fem_pd = (th - t0) / (t1 - t0)
        self.fem_ml = (s - s0) / (s1 - s0)
        inreg = np.zeros(len(X), bool)
        inreg[region] = True
        self.fem_in_grid = inreg
        self.fem_row = np.where(inreg, np.clip((self.fem_pd * 3).astype(int), 0, 2), -1)
        self.fem_col = np.where(inreg, np.clip((self.fem_ml * 3).astype(int), 0, 2), -1)
        self.fem_circle = (cu, cw, t0, t1)

    # ------------------------------------------------------------------ metrics
    def region_frames(self, region):
        """Per-frame metrics for 'patella' or 'femur'. Returns dict of arrays."""
        if region == "patella":
            raw = self.pat_raw
            row, col = self.pat["row"], self.pat["col"]
            pdn, mln = self.pat["pd_norm"], self.pat["ml_norm"]
            disp = np.column_stack([self.pat["ml_mm"], self.pat["pd_mm"], np.zeros(len(pdn))])
        else:
            raw = self.fem_raw
            row, col, pdn, mln = self.fem_row, self.fem_col, self.fem_pd, self.fem_ml
            disp = self.fem_xyz
        n = len(self.frames)
        out = {k: np.zeros(n) for k in ("force", "area", "mean_press", "p95", "max_press")}
        for k in ("cop_pd", "cop_ml", "top5_pd", "top5_ml"):
            out[k] = np.full(n, np.nan)
        out["cop_xyz"] = np.full((n, 3), np.nan)
        out["top5_xyz"] = np.full((n, 3), np.nan)
        out["cell_force"] = np.zeros((n, 3, 3))
        out["cell_area"] = np.zeros((n, 3, 3))
        out["grid_force_frac"] = np.full(n, np.nan)
        out["outside_area"] = np.zeros(n)
        fidx = {f: i for i, f in enumerate(self.frames)}
        order = np.argsort(raw["frame"], kind="stable")
        fr_sorted = raw["frame"][order]
        bounds = np.searchsorted(fr_sorted, self.frames, side="left"), \
            np.searchsorted(fr_sorted, self.frames, side="right")
        for i in range(n):
            sel = order[bounds[0][i]:bounds[1][i]]
            p = raw["pressure"][sel]
            a = raw["area"][sel]
            fac = raw["facet"][sel]
            m = p > 0
            p, a, fac = p[m], a[m], fac[m]
            if len(p) == 0:
                continue
            F = p * a
            out["force"][i] = F.sum()
            out["area"][i] = a.sum()
            out["mean_press"][i] = F.sum() / a.sum()
            out["max_press"][i] = p.max()
            o = np.argsort(-p)
            cum = np.cumsum(a[o])
            k = np.searchsorted(cum, 0.05 * a.sum()) + 1
            top = o[:k]
            out["p95"][i] = p[o[min(k - 1, len(o) - 1)]]
            out["cop_pd"][i] = (F * pdn[fac]).sum() / F.sum()
            out["cop_ml"][i] = (F * mln[fac]).sum() / F.sum()
            out["cop_xyz"][i] = (F[:, None] * disp[fac]).sum(0) / F.sum()
            at = a[top]
            out["top5_pd"][i] = (at * pdn[fac[top]]).sum() / at.sum()
            out["top5_ml"][i] = (at * mln[fac[top]]).sum() / at.sum()
            out["top5_xyz"][i] = (at[:, None] * disp[fac[top]]).sum(0) / at.sum()
            g = row[fac] >= 0                                    # facets inside the grid
            np.add.at(out["cell_force"][i], (row[fac][g], col[fac][g]), F[g])
            np.add.at(out["cell_area"][i], (row[fac][g], col[fac][g]), a[g])
            out["grid_force_frac"][i] = F[g].sum() / F.sum()
            out["outside_area"][i] = a[~g].sum()
        with np.errstate(invalid="ignore", divide="ignore"):
            out["cell_press"] = np.where(out["cell_area"] > 0, out["cell_force"] / out["cell_area"], 0)
            tot = out["cell_force"].sum((1, 2))[:, None]          # force inside the grid
            out["row_share"] = np.where(tot > 0, out["cell_force"].sum(2) / tot, np.nan)
            out["col_share"] = np.where(tot > 0, out["cell_force"].sum(1) / tot, np.nan)
        for k in ("cop_pd", "cop_ml", "top5_pd", "top5_ml"):
            out[k + "_s"] = smooth(out[k])
        out["cop_xyz_s"] = np.column_stack([smooth(out["cop_xyz"][:, j]) for j in range(3)])
        out["top5_xyz_s"] = np.column_stack([smooth(out["top5_xyz"][:, j]) for j in range(3)])
        return out


def smooth(v, n=5):
    v = np.asarray(v, float)
    out = np.full_like(v, np.nan)
    h = n // 2
    for i in range(len(v)):
        w = v[max(0, i - h):i + h + 1]
        w = w[~np.isnan(w)]
        if len(w) and not np.isnan(v[i]):
            out[i] = w.mean()
    return out


def bands(flex, R):
    """15-degree band summaries of one region."""
    out = []
    for lo, hi in BANDS:
        m = (flex >= lo) & ((flex < hi) if hi < 90 else (flex <= hi))
        c = m & (R["force"] > 0)                           # frames with contact
        incell = R["cell_area"][m] > 0
        with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            # cell value = mean of the frame cell pressure over the frames where the cell
            # is in contact 
            cp = np.nanmean(np.where(incell, R["cell_press"][m], np.nan), 0)
            ca = np.nanmean(np.where(incell, R["cell_area"][m], np.nan), 0)
            cf = R["cell_force"][m].sum(0)
            pooled = np.where(R["cell_area"][m].sum(0) > 0, cf / R["cell_area"][m].sum(0), 0.0)
        cp = np.nan_to_num(cp)
        ca = np.nan_to_num(ca)
        d = {"lo": lo, "hi": hi, "n_frames": int(m.sum()), "n_contact_frames": int(c.sum()),
             "cell_press": cp, "cell_press_pooled": pooled, "cell_area_mean": ca,
             "cell_force_mean": cf / max(m.sum(), 1),
             "force": float(R["force"][m].mean()) if m.any() else np.nan,
             "area_all_frames": float(R["area"][m].mean()) if m.any() else np.nan,
             # area shown in the figures: sum of the mean cell areas (+ the mean area of the
             # contact outside the grid, femur only: condyles at deep flexion)
             "area": float(ca.sum() + (np.mean(R["outside_area"][m][R["outside_area"][m] > 0])
                                       if (R["outside_area"][m] > 0).any() else 0.0)),
             "contact_frac": float(c.sum() / max(m.sum(), 1))}
        for k in ("mean_press", "p95", "max_press"):
            d[k] = float(R[k][c].mean()) if c.any() else np.nan
        for k in ("cop_pd", "cop_ml", "top5_pd", "top5_ml"):
            d[k] = float(np.nanmean(R[k][m])) if np.isfinite(R[k][m]).any() else np.nan
        d["grid_force_frac"] = (float(np.nanmean(R["grid_force_frac"][c])) if c.any()
                                else np.nan)
        d["row_share"] = np.nanmean(R["row_share"][c], 0) if c.any() else np.full(3, np.nan)
        d["col_share"] = np.nanmean(R["col_share"][c], 0) if c.any() else np.full(3, np.nan)
        d["mask"] = m
        out.append(d)
    return out


# --------------------------------------------------------------------------- tables
def write_tables(models, out_dir, patient):
    """Long-format CSVs (one row per patient/variant/region/frame...) for statistics."""
    os.makedirs(out_dir, exist_ok=True)
    fr = open(os.path.join(out_dir, "frames_%s.csv" % patient), "w")
    ce = open(os.path.join(out_dir, "cells_%s.csv" % patient), "w")
    bd = open(os.path.join(out_dir, "bands_%s.csv" % patient), "w")
    bc = open(os.path.join(out_dir, "band_cells_%s.csv" % patient), "w")
    share_cols = ",".join("share_%s" % r for r in ROWS) + "," + ",".join("share_%s" % c for c in COLS)
    fr.write("patient,variant,side,region,frame,flex_angle,force_N,area_mm2,mean_press_MPa,"
             "p95_MPa,max_press_MPa,cop_pd_norm,cop_ml_norm,top5_pd_norm,top5_ml_norm,"
             "cop_pd_norm_s5,cop_ml_norm_s5,top5_pd_norm_s5,top5_ml_norm_s5,%s,grid_force_frac\n" % share_cols)
    ce.write("patient,variant,side,region,frame,flex_angle,row,col,row_name,col_name,force_N,"
             "area_mm2,press_MPa\n")
    bd.write("patient,variant,side,region,band,n_frames,n_contact_frames,force_N,area_cells_mm2,"
             "area_mean_mm2,mean_press_MPa,p95_MPa,"
             "max_press_MPa,cop_pd_norm,cop_ml_norm,top5_pd_norm,top5_ml_norm,%s,grid_force_frac\n" % share_cols)
    bc.write("patient,variant,side,region,band,row,col,row_name,col_name,press_MPa,"
             "press_pooled_MPa,mean_area_mm2,mean_force_N\n")
    g = lambda x: "" if x is None or (isinstance(x, float) and np.isnan(x)) else "%.6g" % x
    for var, M in models.items():
        for reg in ("patella", "femur"):
            R = M.metrics[reg]
            for i, f in enumerate(M.frames):
                vals = [R[k][i] for k in ("force", "area", "mean_press", "p95", "max_press",
                                          "cop_pd", "cop_ml", "top5_pd", "top5_ml", "cop_pd_s",
                                          "cop_ml_s", "top5_pd_s", "top5_ml_s")]
                vals += list(R["row_share"][i]) + list(R["col_share"][i]) + [R["grid_force_frac"][i]]
                fr.write("%s,%s,%s,%s,%d,%.4f,%s\n" % (patient, var, M.side, reg, f, M.flex[i],
                                                      ",".join(g(v) for v in vals)))
                for r in range(3):
                    for c in range(3):
                        ce.write("%s,%s,%s,%s,%d,%.4f,%d,%d,%s,%s,%s,%s,%s\n"
                                 % (patient, var, M.side, reg, f, M.flex[i], r, c, ROWS[r],
                                    COLS[c], g(R["cell_force"][i, r, c]),
                                    g(R["cell_area"][i, r, c]), g(R["cell_press"][i, r, c])))
            for b in M.bands[reg]:
                name = "%d-%d" % (b["lo"], b["hi"])
                vals = [b[k] for k in ("force", "area", "area_all_frames", "mean_press", "p95",
                                       "max_press", "cop_pd", "cop_ml", "top5_pd", "top5_ml")]
                vals += list(b["row_share"]) + list(b["col_share"]) + [b["grid_force_frac"]]
                bd.write("%s,%s,%s,%s,%s,%d,%d,%s\n" % (patient, var, M.side, reg, name,
                                                        b["n_frames"], b["n_contact_frames"],
                                                        ",".join(g(v) for v in vals)))
                for r in range(3):
                    for c in range(3):
                        bc.write("%s,%s,%s,%s,%s,%d,%d,%s,%s,%s,%s,%s,%s\n"
                                 % (patient, var, M.side, reg, name, r, c, ROWS[r], COLS[c],
                                    g(b["cell_press"][r, c]), g(b["cell_press_pooled"][r, c]),
                                    g(b["cell_area_mean"][r, c]),
                                    g(b["cell_force_mean"][r, c])))
    for f in (fr, ce, bd, bc):
        f.close()
    with open(os.path.join(out_dir, "femur_grid_%s.csv" % patient), "w") as f:
        f.write("patient,variant,facet,pd_norm,ml_norm,row,col,in_trochlea\n")
        for var, M in models.items():
            inreg = M.fem_in_grid
            for j in range(len(M.fem_pd)):
                f.write("%s,%s,%d,%.5f,%.5f,%d,%d,%d\n" % (patient, var, j, M.fem_pd[j],
                                                          M.fem_ml[j], M.fem_row[j],
                                                          M.fem_col[j], inreg[j]))


def check_patella_ml(M, mode="auto"):
    """The patella medial/lateral columns come from ML_GLOBAL in pfj_config.py. Old configs
    sometimes had the wrong sign (right knees). Patella and femur contact must move together
    medio-laterally, so a clearly negative correlation means the patella grid is mirrored."""
    P, F = M.region_frames("patella"), M.region_frames("femur")
    ok = np.isfinite(P["cop_ml"]) & np.isfinite(F["cop_ml"])
    r = np.corrcoef(P["cop_ml"][ok], F["cop_ml"][ok])[0, 1] if ok.sum() > 5 else np.nan
    flip = (mode is True) or (mode == "auto" and r < -0.3)
    if flip:
        M.pat["ml_mm"] = -M.pat["ml_mm"]
        M.pat["ml_norm"] = 1 - M.pat["ml_norm"]
        M.pat["col"] = 2 - M.pat["col"]
        print("    patella medial/lateral columns were mirrored (patella-femur CoP correlation "
              "%.2f) -> flipped" % r)
    elif mode == "auto" and not (r > 0.3):
        print("    WARNING: cannot confirm the patella medial/lateral orientation (correlation "
              "%.2f) - check the figure" % r)
    M.patella_ml_check = (r, flip)


def analyse(folders, side, patient, out_dir, femur_axes=None, pf_cutoff_mm=5.0, make_figures=True,
            group="", patella_flip="auto"):
    """folders: {variant name: OUT folder}. Writes tables (+ GIFs and window PNGs)."""
    models = {}
    for var, folder in folders.items():
        M = Model(folder, side, femur_axes, pf_cutoff_mm, label=var)
        check_patella_ml(M, patella_flip)
        M.metrics = {r: M.region_frames(r) for r in ("patella", "femur")}
        M.bands = {r: bands(M.flex, M.metrics[r]) for r in ("patella", "femur")}
        models[var] = M
        print("  %-8s %d frames, flexion %.1f -> %.1f deg, trochlea %d facets (notch top at "
              "%.0f deg)" % (var, len(M.frames), M.flex.min(), M.flex.max(), len(M.fem_region),
                             M.fem_notch_deg))
    write_tables(models, out_dir, patient)
    print("  tables -> %s" % out_dir)
    if make_figures:
        from . import figures
        vmax = figures.colour_max(models)
        for var, M in models.items():
            gif = os.path.join(out_dir, "%s_%s_frames.gif" % (patient, var))
            figures.make_gif(M, patient, var, group, vmax, gif)
            png = os.path.join(out_dir, "%s_%s_windows.png" % (patient, var))
            figures.make_windows(M, patient, var, group, vmax, png)
            print("  figures -> %s, %s" % (os.path.basename(gif), os.path.basename(png)))
    return models


def load_axes(path):
    if path and os.path.exists(path):
        with open(path) as f:
            return json.load(f)["femur_axes"]
    return None
