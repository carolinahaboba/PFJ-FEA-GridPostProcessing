"""GIF (frame by frame) and 15-degree window figures, in the style used for the lab presentations.

Patella: book view, medial on the left. Femur: seen from the front, view tilted with
flexion, medial on the right. Left knees are therefore mirrored to the right-knee layout
automatically (all positions are measured medial -> lateral).
"""
import numpy as np
from scipy.spatial import cKDTree

from .results import COLS, EMPTY

CMAP_COLOURS = ["#f6dccd", "#eba07c", "#d9734b", "#b94f2a", "#8c3418", "#5b220f"]
EMPTY_RGB = np.array([0.925, 0.914, 0.890])
OTHER_RGB = np.array([0.85, 0.845, 0.83])
OUTLINE = "#1f9a73"
COP_C = "#1f4e9c"


def _cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("pfj", CMAP_COLOURS)


def colour_max(models):
    vals = []
    for M in models.values():
        for reg in ("patella", "femur"):
            v = M.metrics[reg]["cell_press"].ravel()
            vals.append(v[v >= EMPTY])
            for b in M.bands[reg]:
                v = b["cell_press"].ravel()
                vals.append(v[v >= EMPTY])
    v = np.concatenate(vals) if vals else np.array([1.0])
    return max(0.4, np.ceil(np.percentile(v, 99) / 0.2) * 0.2) if len(v) else 1.0


# --------------------------------------------------------------------------- rasters
def _smooth_mask(mask, sigma=2.0):
    """Mask with a smooth border (removes the facet 'staircase' of the outline)."""
    from scipy.ndimage import gaussian_filter
    return gaussian_filter(mask.astype(float), sigma) > 0.5


def _fields(view, pts2d, pd, ml):
    """Grid coordinates (0..1) at every pixel, interpolated from the facet centres, so cells
    and grid lines follow the geometry smoothly instead of facet by facet."""
    from scipy.interpolate import LinearNDInterpolator
    from scipy.ndimage import gaussian_filter
    q = np.column_stack([view.X.ravel(), view.Y.ravel()])
    out = []
    for val in (pd, ml):
        f = LinearNDInterpolator(pts2d, val)(q).reshape(view.X.shape)
        bad = np.isnan(f)
        if bad.any():                                   # outside the hull: nearest value
            d, k = cKDTree(pts2d).query(q[bad.ravel()])
            f[bad] = val[k]
        out.append(gaussian_filter(f, 1.5))
    view.pd_field, view.ml_field = out
    inside = view.mask
    view.prow = np.where(inside, np.clip((view.pd_field * 3).astype(int), 0, 2), -1)
    view.pcol = np.where(inside, np.clip((view.ml_field * 3).astype(int), 0, 2), -1)


class PatellaView:
    def __init__(self, M, px=0.25):
        self.xy = np.column_stack([M.pat["ml_mm"], M.pat["pd_mm"]])
        self.row, self.col = M.pat["row"], M.pat["col"]
        lo, hi = self.xy.min(0) - 1.5, self.xy.max(0) + 1.5
        gx = np.arange(lo[0], hi[0], px)
        gy = np.arange(lo[1], hi[1], px)
        X, Y = np.meshgrid(gx, gy)
        d, idx = cKDTree(self.xy).query(np.column_stack([X.ravel(), Y.ravel()]))
        spacing = np.median(cKDTree(self.xy).query(self.xy, k=2)[0][:, 1])
        self.mask = _smooth_mask((d < 1.6 * spacing).reshape(X.shape))
        self.fac = idx.reshape(X.shape)
        self.extent = (gx[0], gx[-1], gy[0], gy[-1])
        self.X, self.Y = X, Y
        self.any = self.mask
        # the patella grid is linear in mm: exact straight lines
        A = np.column_stack([self.xy, np.ones(len(self.xy))])
        Q = np.column_stack([X.ravel(), Y.ravel(), np.ones(X.size)])
        self.pd_field = (Q @ np.linalg.lstsq(A, M.pat["pd_norm"], rcond=None)[0]).reshape(X.shape)
        self.ml_field = (Q @ np.linalg.lstsq(A, M.pat["ml_norm"], rcond=None)[0]).reshape(X.shape)
        self.prow = np.where(self.mask, np.clip((self.pd_field * 3).astype(int), 0, 2), -1)
        self.pcol = np.where(self.mask, np.clip((self.ml_field * 3).astype(int), 0, 2), -1)

    def project(self, p):
        return p[..., 0], p[..., 1]


class FemurView:
    def __init__(self, M, tilt_deg, px=0.3):
        t = np.radians(tilt_deg)
        self.up = M.fz * np.cos(t) + M.fy * np.sin(t)
        self.cam = M.fy * np.cos(t) - M.fz * np.sin(t)
        self.right = -M.lateral                      # lateral on the left, medial on the right
        P = M.fem_xyz
        h, v, dep = P @ self.right, P @ self.up, P @ self.cam
        reg = M.fem_region
        lo = np.array([h[reg].min() - 4, v[reg].min() - 14])     # room for the condyles below
        hi = np.array([h[reg].max() + 4, v[reg].max() + 4])
        nx = int((hi[0] - lo[0]) / px) + 1
        ny = int((hi[1] - lo[1]) / px) + 1
        ix = np.round((h - lo[0]) / px).astype(int)
        iy = np.round((v - lo[1]) / px).astype(int)
        spacing = np.sqrt(np.median(M.fem_area))
        r = max(1, int(np.ceil(0.9 * spacing / px)))
        D = np.full((ny, nx), -np.inf)
        offs = [(dx, dy) for dx in range(-r, r + 1) for dy in range(-r, r + 1) if dx * dx + dy * dy <= r * r]
        for dx, dy in offs:
            x, y = ix + dx, iy + dy
            ok = (x >= 0) & (x < nx) & (y >= 0) & (y < ny)
            np.maximum.at(D, (y[ok], x[ok]), dep[ok])
        F = np.full((ny, nx), -1)
        for dx, dy in offs:
            x, y = ix + dx, iy + dy
            ok = (x >= 0) & (x < nx) & (y >= 0) & (y < ny)
            win = ok.copy()
            win[ok] = dep[ok] >= D[y[ok], x[ok]]
            F[y[win], x[win]] = np.nonzero(win)[0]
        inreg = np.zeros(len(P), bool)
        inreg[reg] = True
        fac = np.where(F >= 0, F, 0)
        self.any = _smooth_mask(F >= 0)
        self.mask = _smooth_mask((F >= 0) & inreg[fac]) & self.any
        self.extent = (lo[0], lo[0] + (nx - 1) * px, lo[1], lo[1] + (ny - 1) * px)
        gx = np.linspace(self.extent[0], self.extent[1], nx)
        gy = np.linspace(self.extent[2], self.extent[3], ny)
        self.X, self.Y = np.meshgrid(gx, gy)
        vis = np.unique(F[(F >= 0) & inreg[fac]])                # trochlea facets in view
        _fields(self, np.column_stack([h[vis], v[vis]]), M.fem_pd[vis], M.fem_ml[vis])

    def project(self, p):
        return p @ self.right, p @ self.up


def _draw(ax, view, cell_vals, vmax, cmap, cell_area=None, marks=None, paths=None, femur=False,
          small=False):
    rgb = np.ones(view.mask.shape + (3,))
    if femur:
        rgb[view.any] = OTHER_RGB
    rgb[view.mask] = EMPTY_RGB
    r, c = view.prow, view.pcol
    vals = np.where(view.mask, cell_vals[np.maximum(r, 0), np.maximum(c, 0)], -1.0)
    hot = view.mask & (vals >= EMPTY)
    rgb[hot] = np.array(cmap(np.clip(vals[hot] / vmax, 0, 1)))[:, :3]
    ax.imshow(rgb, origin="lower", extent=view.extent, interpolation="bilinear")
    # grid lines (smooth: thirds of the grid coordinates) and outline
    pdf = np.where(view.mask, view.pd_field, np.nan)
    mlf = np.where(view.mask, view.ml_field, np.nan)
    ax.contour(view.X, view.Y, pdf, levels=[1 / 3, 2 / 3], colors="0.55", linewidths=0.7)
    ax.contour(view.X, view.Y, mlf, levels=[1 / 3, 2 / 3], colors="0.55", linewidths=0.7)
    ax.contour(view.X, view.Y, view.mask.astype(float), levels=[0.5], colors=OUTLINE,
               linewidths=1.8)
    fs = 8 if small else 9
    for i in range(3):
        for j in range(3):
            m = view.mask & (r == i) & (c == j)
            if not m.any() or cell_vals[i, j] < EMPTY:
                continue
            x, y = view.X[m].mean(), view.Y[m].mean()
            dark = cell_vals[i, j] / vmax > 0.55
            col = "white" if dark else "0.15"
            if cell_area is not None:
                ax.text(x, y + 1.2, "%.2f" % cell_vals[i, j], ha="center", va="center",
                        fontsize=fs + 1, color=col)
                ax.text(x, y - 1.6, "%.0f mm²" % cell_area[i, j], ha="center", va="center",
                        fontsize=fs - 3, color=col)
            else:
                ax.text(x, y, "%.2f" % cell_vals[i, j], ha="center", va="center", fontsize=fs,
                        color=col)
    if paths:
        for p in paths:
            ok = ~np.isnan(p[0])
            ax.plot(p[0][ok], p[1][ok], color="#3b4a6b", lw=0.8, alpha=0.8)
    if marks:
        cop, top = marks
        if top is not None and not np.isnan(top[0]):
            ax.plot(top[0], top[1], "o", ms=11, mfc="none", mec="black", mew=2.2)
        if cop is not None and not np.isnan(cop[0]):
            ax.plot(cop[0], cop[1], "o", ms=7, mfc=COP_C, mec="white", mew=1.2)
    ax.set_xlim(view.extent[0], view.extent[1])
    ax.set_ylim(view.extent[2], view.extent[3])
    ax.set_aspect("equal")
    ax.axis("off")


def _labels(ax, view, femur, fs=7.5):
    x0, x1, y0, y1 = view.extent
    names = {"medial": "med", "central": "cen", "lateral": "lat"}
    for k, name in enumerate(COLS):                      # positions = real column centres
        m = view.pcol == k
        if m.any():
            ax.text(view.X[m].mean(), y1 + 0.04 * (y1 - y0), names[name], ha="center",
                    va="bottom", fontsize=fs, color="0.3")
    for k, name in enumerate(("dist", "mid", "prox")):
        m = view.prow == k
        if m.any():
            ax.text(x0 - 0.04 * (x1 - x0), view.Y[m].mean(), name, ha="right",
                    va="center", fontsize=fs, color="0.3")


def _tilt_gif(flex):
    return float(np.clip(np.round(0.8 * flex / 5) * 5, 0, 80))


def make_gif(M, patient, variant, group, vmax, path, step=1, ms=230):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image

    cmap = _cmap()
    pv = PatellaView(M)
    P, F = M.metrics["patella"], M.metrics["femur"]
    views = {}
    frames = []
    for i in range(0, len(M.frames), step):
        tilt = _tilt_gif(M.flex[i])
        if tilt not in views:
            views[tilt] = FemurView(M, tilt)
        fv = views[tilt]
        fig = plt.figure(figsize=(9.4, 5.0), dpi=100)
        fig.text(0.02, 0.93, "%.1f°" % M.flex[i], fontsize=17, weight="bold")
        fig.text(0.98, 0.95, "%s · %s%s" % (patient, variant, (" · " + group) if group else ""),
                 fontsize=8, ha="right", color="0.4")
        a1 = fig.add_axes([0.07, 0.17, 0.40, 0.66])
        a2 = fig.add_axes([0.55, 0.17, 0.40, 0.66])
        _draw(a1, pv, P["cell_press"][i], vmax, cmap, P["cell_area"][i],
              marks=(P["cop_xyz_s"][i, :2], P["top5_xyz_s"][i, :2]))
        _labels(a1, pv, False)
        _draw(a2, fv, F["cell_press"][i], vmax, cmap, F["cell_area"][i], femur=True,
              marks=(fv.project(F["cop_xyz_s"][i]), fv.project(F["top5_xyz_s"][i])))
        _labels(a2, fv, True)
        a1.set_title("Patella cartilage", fontsize=10, pad=16)
        a2.set_title("Femur trochlea (view tilted %d° with flexion)" % tilt, fontsize=10, pad=16)
        for ax, R, x in ((a1, P, 0.27), (a2, F, 0.75)):
            fig.text(x, 0.115, "area %.0f mm²   force %.0f N   p95 %.2f MPa"
                     % (R["area"][i], R["force"][i], R["p95"][i]), ha="center", fontsize=9)
        cax = fig.add_axes([0.08, 0.045, 0.34, 0.022])
        _colorbar(fig, cax, cmap, vmax)
        fig.text(0.44, 0.056, "MPa  •  cells < %.1f MPa empty  •  blue dot = CoP  •  ring = "
                 "top-5%% centre (5-frame avg)" % EMPTY, fontsize=7, color="0.35", va="center")
        fig.canvas.draw()
        img = np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy()
        plt.close(fig)
        frames.append(Image.fromarray(img).convert("P", palette=Image.ADAPTIVE, colors=128))
    frames[0].save(path, save_all=True, append_images=frames[1:], duration=ms, loop=0)


def _colorbar(fig, cax, cmap, vmax):
    import matplotlib as mpl
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0, vmax), cmap=cmap),
                      cax=cax, orientation="horizontal")
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7)


def make_windows(M, patient, variant, group, vmax, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cmap = _cmap()
    pv = PatellaView(M)
    fv0, fv55 = FemurView(M, 0), FemurView(M, 55)
    fig, axs = plt.subplots(2, 6, figsize=(20, 8.6), dpi=120)
    fig.subplots_adjust(left=0.05, right=0.99, top=0.88, bottom=0.14, wspace=0.18, hspace=0.45)
    for k, reg in enumerate(("patella", "femur")):
        R = M.metrics[reg]
        for j, b in enumerate(M.bands[reg]):
            ax = axs[k, j]
            m = b["mask"]
            if reg == "patella":
                view = pv
                cop = np.nanmean(R["cop_xyz_s"][m, :2], 0) if m.any() else None
                top = np.nanmean(R["top5_xyz_s"][m, :2], 0) if m.any() else None
                paths = [(R["cop_xyz_s"][m, 0], R["cop_xyz_s"][m, 1]),
                         (R["top5_xyz_s"][m, 0], R["top5_xyz_s"][m, 1])]
            else:
                view = fv0 if b["hi"] <= 45 else fv55
                c3 = np.nanmean(R["cop_xyz_s"][m], 0) if m.any() else np.full(3, np.nan)
                t3 = np.nanmean(R["top5_xyz_s"][m], 0) if m.any() else np.full(3, np.nan)
                cop, top = view.project(c3), view.project(t3)
                paths = [view.project(R["cop_xyz_s"][m]), view.project(R["top5_xyz_s"][m])]
            _draw(ax, view, b["cell_press"], vmax, cmap, marks=(cop, top), paths=paths,
                  femur=(reg == "femur"), small=True)
            _labels(ax, view, reg == "femur", fs=7)
            if k == 0:
                ax.set_title("%d–%d°" % (b["lo"], b["hi"]), fontsize=15, weight="bold", pad=18)
            ax.text(0.5, -0.06, "force %.0f N · area %.0f mm²\np95 %.2f MPa"
                    % (b["force"], b["area"], b["p95"]), transform=ax.transAxes, ha="center",
                    va="top", fontsize=8.5)
    fig.text(0.012, 0.70, "patella\n(medial left)", rotation=90, va="center", ha="center",
             fontsize=10, color="0.3")
    fig.text(0.012, 0.32, "femur trochlea\n(0–45° front view, 45–90° tilted 55°)", rotation=90,
             va="center", ha="center", fontsize=10, color="0.3")
    fig.suptitle("%s  ·  flexion windows%s  ·  %s  ·  %s knee%s"
                 % (patient, (" · " + group) if group else "", variant,
                    "right" if M.side == "R" else "left", "" if M.side == "R" else ", mirrored"),
                 fontsize=13)
    cax = fig.add_axes([0.30, 0.05, 0.40, 0.018])
    _colorbar(fig, cax, cmap, vmax)
    fig.text(0.5, 0.012, "band-average cell pressure (MPa)  •  blue dot = mean CoP  •  ring = "
             "mean top-5% centre  •  thin lines = their path in the band (5-frame smoothed)",
             ha="center", fontsize=9, color="0.35")
    fig.savefig(path)
    plt.close(fig)
