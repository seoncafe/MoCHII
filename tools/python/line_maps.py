"""Surface-brightness images of a set of optical lines, their ratio maps, and
radial profiles about a center.

Built on EmisData.line_map (mochii_output.py): each image is the projection
of the code's leaf emissivities, a cube leaf as a square and a clump as a
uniform sphere, with the leaf luminosity conserved.  The images are the
intrinsic emission: no dust or gas attenuation along the line of sight is
applied (the emissivities are those of the converged state; the line is
taken as optically thin).

    import sys; sys.path.insert(0, ".../MoCHII/tools/python")
    from mochii_output import EmisData
    import line_maps as lm
    e = EmisData("run_emis.h5")
    im = lm.line_images(e, axis="z", npix=256)
    lm.print_check(lm.luminosity_check(e, im))
    lm.draw_line_images([("run", im)])
    lm.draw_ratio_maps([("run", im)])

Lines (vacuum wavelengths of the code's line set, `wl_<block>`):
H alpha 6564.60, H beta 4862.70 (block 'h'), [N II] 6585.27, [S II]
6718.29 + 6732.67, [O II] 3727.09 + 3729.84, [O III] 5008.24, He I 5877.27
(block 'hei'; drawn and profiled only when named).  The labels
use the customary air wavelengths.

Ratio maps mask the pixels where the denominator line is fainter than
mask_frac (default MASK_FRAC = 1e-3) of its brightest pixel, or where either
line is zero; the density diagnostic [S II] 6716/6731 is masked on the
[S II] doublet sum.

Radial profiles (radial_profiles, below): the luminosity of each line in
annuli of projected radius and in 3D shells about a center, the shell means
of the state (x_HII, x_HeII, T_e, n_e, gas volume weighted) and the ratio
profiles of the annulus sums, with every leaf split exactly at the bin edges
(see the comment above shell_sums).

    prof = lm.radial_profiles(e, np.linspace(0, 4, 61))
    lm.print_profile_checks([("run", prof)])
    lm.draw_profile_files([("run", prof)], "run", out_dir=".")
"""
import numpy as np

# name: (label, [(block, vacuum wavelength [A]), ...])
LINES = {
    "Ha": (r"H$\alpha$ 6563", [("h", 6564.60)]),
    "Hb": (r"H$\beta$ 4861", [("h", 4862.70)]),
    "NII": ("[N II] 6584", [("n_2", 6585.27)]),
    "SII": ("[S II] 6716+6731", [("s_2", 6718.29), ("s_2", 6732.67)]),
    "OII": ("[O II] 3726+3729", [("o_2", 3727.09), ("o_2", 3729.84)]),
    "OIII": ("[O III] 5007", [("o_3", 5008.24)]),
    "SII6716": ("[S II] 6716", [("s_2", 6718.29)]),
    "SII6731": ("[S II] 6731", [("s_2", 6732.67)]),
    "HeI": ("He I 5876", [("hei", 5877.27)]),
}
IMAGE_LINES = ("Ha", "Hb", "NII", "SII", "OII", "OIII")
# (numerator, denominator, line that sets the mask)
RATIOS = (("NII", "Ha", "Ha"), ("SII", "Ha", "Ha"), ("OIII", "Hb", "Hb"),
          ("OII", "Hb", "Hb"), ("SII6716", "SII6731", "SII"))
MASK_FRAC = 1.0e-3


def has_line(e, name):
    """True when every component of the line is in the emissivity file."""
    return all(b in e.emis for b, _ in LINES[name][1])


def line_images(e, names=None, axis="z", npix=256, bounds=None):
    """Specific intensity [erg/s/cm^2/sr] of each line present in ``e``.

    Returns dict(images={name: image (npix, npix), index [u, v]},
    extent=(lo, hi, lo, hi) [code units], apix_cm2=pixel area [cm^2],
    axis=axis).  A doublet is the sum of its components."""
    names = [n for n in (names or LINES) if has_line(e, n)]
    out, ext, apix = {}, None, None
    for n in names:
        img = 0.0
        for b, wl in LINES[n][1]:
            im, ext = e.line_map(b, wl, axis=axis, npix=npix, bounds=bounds,
                                 unit="intensity")
            img = img + im
        out[n] = img
    if ext is not None:
        apix = ((ext[1] - ext[0]) / npix * e.dist_cm)**2
    return dict(images=out, extent=ext, apix_cm2=apix, axis=axis)


def luminosity_check(e, im):
    """Image luminosity 4 pi sum(I) A_pix against EmisData.line_luminosity
    (sum of emissivity x volume) for every line of the images; rows of
    (name, L_image, L_emis, L_image/L_emis - 1)."""
    rows = []
    for n, img in im["images"].items():
        L_img = 4.0 * np.pi * img.sum() * im["apix_cm2"]
        L_em = sum(e.line_luminosity(b, wl) for b, wl in LINES[n][1])
        rows.append((n, L_img, L_em, L_img / L_em - 1.0 if L_em > 0
                     else np.nan))
    return rows


def plain(name):
    """The label of a line without TeX, for printed tables."""
    return (LINES[name][0].replace(r"H$\alpha$", "H alpha")
            .replace(r"H$\beta$", "H beta"))


def print_check(rows, label=""):
    for n, li, le, d in rows:
        print(f"{label:20s} {plain(n):18s} image {li:.6e}  "
              f"line_luminosity {le:.6e}  ratio-1 {d:+.1e}")


def line_weighted_state(e, names=("Ha", "SII", "OIII")):
    """T_e and n_e of the emitting gas, weighted by each line's luminosity
    in every leaf: {name: (T_e [K], n_e [cm^-3])} for the lines present."""
    out = {}
    for n in names:
        if not has_line(e, n):
            continue
        w = sum(e.emis[b][e.find_line(b, wl)] for b, wl in LINES[n][1])
        w = w * e.vol_cm3
        if w.sum() > 0:
            out[n] = (float((w * e.fields["T_e"]).sum() / w.sum()),
                      float((w * e.fields["n_e"]).sum() / w.sum()))
    return out


def ratio_image(im, num, den, mask_line, mask_frac=MASK_FRAC):
    """num/den with NaN where mask_line < mask_frac * its maximum or where
    either line is zero; None when a line is missing."""
    I = im["images"]
    if num not in I or den not in I or mask_line not in I:
        return None
    a, b, m = I[num], I[den], I[mask_line]
    with np.errstate(divide="ignore", invalid="ignore"):
        r = a / b
    bad = (m < mask_frac * m.max()) | (a <= 0) | (b <= 0)
    r[bad] = np.nan
    return r


def _text(plt, s):
    """Run labels may hold underscores; escape them under text.usetex."""
    return s.replace("_", r"\_") if plt.rcParams["text.usetex"] else s


def _setup(out):
    """pyplot in the backend the caller chose (inline in a notebook; a
    script that only writes files selects Agg itself)."""
    import matplotlib.pyplot as plt
    return plt


def _image_grid(plt, nrun, nq, runs_in_columns):
    """Figure of nrun x nq panels (runs in rows, quantities in columns, or
    the transpose).  Returns (fig, panel(i_run, j_quantity), axes of
    quantity j, colorbar location, the bottom row of axes)."""
    nr, nc = (nq, nrun) if runs_in_columns else (nrun, nq)
    fig, axs = plt.subplots(nr, nc, figsize=(1.9 * nc + 0.6, 1.85 * nr + 0.7),
                            squeeze=False, constrained_layout=True)
    if runs_in_columns:
        return (fig, (lambda i, j: axs[j, i]), (lambda j: axs[j, :]),
                "right", axs[-1])
    return (fig, (lambda i, j: axs[i, j]), (lambda j: axs[:, j]), "bottom",
            axs[-1])


def _show(ax, data, im, lab, scale, **kw):
    """imshow of one map in the frame of the run: the extent divided by
    scale[lab] when scale is given, with a dashed circle of radius 1 (the
    scale radius, e.g. R_S) about the center."""
    s = (scale or {}).get(lab, 1.0)
    h = ax.imshow(data.T, origin="lower",
                  extent=[x / s for x in im["extent"]], **kw)
    if scale:
        import matplotlib.patches as mpatches
        ax.add_patch(mpatches.Circle((0.0, 0.0), 1.0, fill=False, lw=0.6,
                                     ls="--", color="w"))
    return h


def draw_line_images(runs, names=IMAGE_LINES, out=None, dyn=1.0e4,
                     unit_label="[pc]", suptitle=None, scale=None,
                     runs_in_columns=False):
    """Runs [(label, line_images dict)] in rows (in columns with
    runs_in_columns) against the lines.  log10 of the intrinsic specific
    intensity, one color range per line common to all runs (dyn decades
    below the brightest pixel).  scale: {label: radius divisor} (e.g. R_S),
    which also draws the circle of radius 1."""
    plt = _setup(out)
    names = [n for n in names if any(n in im["images"] for _, im in runs)]
    fig, panel, column, loc, bottom = _image_grid(plt, len(runs), len(names),
                                          runs_in_columns)
    for j, n in enumerate(names):
        vmax = max(im["images"][n].max() for _, im in runs
                   if n in im["images"])
        lo, hi = np.log10(vmax / dyn), np.log10(vmax)
        h = None
        for i, (lab, im) in enumerate(runs):
            ax = panel(i, j)
            if n not in im["images"]:
                ax.text(0.5, 0.5, "no metals\nin this run", ha="center",
                        va="center", fontsize=7, transform=ax.transAxes)
                ax.set_xticks([]); ax.set_yticks([])
                continue
            img = im["images"][n]
            with np.errstate(divide="ignore"):
                show = np.log10(np.where(img > 0, img, np.nan))
            h = _show(ax, show, im, lab, scale, cmap="inferno", vmin=lo,
                      vmax=hi)
            ax.set_title(_text(plt, lab) + ": " + LINES[n][0], fontsize=6.5)
            ax.tick_params(labelsize=6)
        cb = fig.colorbar(h, ax=column(j), shrink=0.8, aspect=30,
                          location=loc)
        cb.ax.tick_params(labelsize=6)
        cb.set_label(r"log $I$ [erg s$^{-1}$ cm$^{-2}$ sr$^{-1}$]",
                     fontsize=6)
    for ax in bottom:
        ax.set_xlabel(unit_label, fontsize=6)
    fig.suptitle(suptitle or "intrinsic line emission (no attenuation)",
                 fontsize=8)
    if out is not None:
        fig.savefig(out, dpi=170)
    return fig


def draw_ratio_maps(runs, ratios=RATIOS, out=None, unit_label="[pc]",
                    suptitle=None, mask_frac=MASK_FRAC, scale=None,
                    runs_in_columns=False, log_range=None):
    """Runs in rows (in columns with runs_in_columns) against the ratio
    maps (log10), one color range per ratio common to all runs: the 1-99
    percentiles of the unmasked pixels, or log_range = (lo, hi) of log10
    ratio for every ratio.  scale as in draw_line_images."""
    plt = _setup(out)
    maps = [[ratio_image(im, a, b, m, mask_frac) for a, b, m in ratios]
            for _, im in runs]
    # runs without metal lines have no ratio map: leave them out
    keep_runs = [i for i in range(len(runs))
                 if any(r is not None for r in maps[i])]
    runs = [runs[i] for i in keep_runs]
    maps = [maps[i] for i in keep_runs]
    keep = [j for j in range(len(ratios))
            if any(maps[i][j] is not None for i in range(len(runs)))]
    nr = len(runs)
    fig, panel, column, loc, bottom = _image_grid(plt, nr, len(keep),
                                          runs_in_columns)
    for jj, j in enumerate(keep):
        a, b, _ = ratios[j]
        vals = np.concatenate([np.log10(maps[i][j][np.isfinite(maps[i][j])])
                               for i in range(nr) if maps[i][j] is not None])
        if log_range is not None:
            lo, hi = log_range
        elif vals.size:
            lo, hi = np.percentile(vals, [1, 99])
            if hi - lo < 0.02:
                lo, hi = lo - 0.05, hi + 0.05
        else:
            lo, hi = -1, 1
        title = LINES[a][0] + " / " + LINES[b][0]
        h = None
        for i, (lab, im) in enumerate(runs):
            ax = panel(i, jj)
            r = maps[i][j]
            if r is None:
                ax.text(0.5, 0.5, "no metals\nin this run", ha="center",
                        va="center", fontsize=7, transform=ax.transAxes)
                ax.set_xticks([]); ax.set_yticks([])
                continue
            h = _show(ax, np.log10(r), im, lab, scale, cmap="viridis",
                      vmin=lo, vmax=hi)
            ax.set_facecolor("0.85")
            ax.set_title(_text(plt, lab) + ":\n" + title, fontsize=6)
            ax.tick_params(labelsize=6)
        if h is not None:
            cb = fig.colorbar(h, ax=column(jj), shrink=0.8, aspect=30,
                              location=loc)
            cb.ax.tick_params(labelsize=6)
            cb.set_label("log ratio", fontsize=6)
    for ax in bottom:
        ax.set_xlabel(unit_label, fontsize=6)
    fig.suptitle(suptitle or ("intrinsic line ratios (no attenuation); grey: "
                              "denominator below " + f"{mask_frac:.0e}"
                              + " of its peak"), fontsize=8)
    if out is not None:
        fig.savefig(out, dpi=170)
    return fig


def ratio_summary(im, ratios=RATIOS, mask_frac=MASK_FRAC):
    """Ratio of the image totals and the 5/50/95 percentiles of the
    unmasked pixels, for each ratio present."""
    I = im["images"]
    rows = []
    for a, b, m in ratios:
        r = ratio_image(im, a, b, m, mask_frac)
        if r is None:
            continue
        v = r[np.isfinite(r)]
        rows.append((LINES[a][0] + " / " + LINES[b][0],
                     I[a].sum() / I[b].sum(),
                     *(np.percentile(v, [5, 50, 95]) if v.size
                       else (np.nan,) * 3)))
    return rows


def print_ratio_summary(rows, label=""):
    for name, tot, p5, p50, p95 in rows:
        name = name.replace(r"H$\alpha$", "H alpha").replace(r"H$\beta$",
                                                              "H beta")
        print(f"{label:20s} {name:30s} total {tot:9.4g}   pixels 5/50/95%: "
              f"{p5:9.4g} {p50:9.4g} {p95:9.4g}")


def load_runs(runs, axis="z", npix=256, bounds=None):
    """Images of every line for runs = [(label, path of <base>_emis.h5)]
    on one image grid.  Returns (images, checks): [(label, line_images
    dict)] and [(label, luminosity_check rows)]."""
    from mochii_output import EmisData
    images, checks = [], []
    for lab, path in runs:
        e = EmisData(path)
        im = line_images(e, axis=axis, npix=npix, bounds=bounds)
        im["weighted"] = line_weighted_state(e)
        images.append((lab, im))
        checks.append((lab, luminosity_check(e, im)))
    return images, checks


def print_checks(checks):
    """The luminosity check of every run and the largest |ratio - 1|."""
    worst = 0.0
    for lab, rows in checks:
        print_check(rows, lab)
        worst = max([worst] + [abs(r[3]) for r in rows if np.isfinite(r[3])])
    print(f"largest |image/line_luminosity - 1| = {worst:.1e}")
    return worst


def report(images, checks, mask_frac=MASK_FRAC, ratios=RATIOS):
    """Print the luminosity check and the summary of ``ratios`` of every
    run."""
    print_checks(checks)
    for lab, im in images:
        print_ratio_summary(ratio_summary(im, ratios, mask_frac), lab)
    for lab, im in images:
        print(f"{lab:20s} line-weighted T_e [K], n_e [cm^-3]: " + ";  ".join(
            f"{plain(n)}: {t:.0f}, {ne:.4g}"
            for n, (t, ne) in im.get("weighted", {}).items()))


# --------------------------------------------------------------------------
# radial profiles about a center: projected (annuli) and 3D (shells)
# --------------------------------------------------------------------------
# Leaf geometry: a clump (GRIDTYPE 'clump') is a uniform sphere of radius
# LeafSize/2; a cube leaf is a uniform cube of edge LeafSize.  The total of
# each leaf (volume, x V, luminosity, ...) is split between the shells or annuli
# in proportion to the part of the leaf that lies in each:
#   sphere, 3D shell     exact: the volume of a ball-sphere intersection
#                        (ball_sphere_volume) differenced between the edges;
#   cube, 3D shell       N_SUB^3 = 8^3 sub-cubes at their midpoints (on a
#                        staircase sphere of 40^3 cells and shells 0.6 cell
#                        wide, the largest error of a shell fraction is
#                        1.3e-4 against 8.7e-3 for the cell center alone);
#   sphere, annulus      the sphere-cylinder intersection volume (Gauss-
#                        Legendre over the line of sight of the exact
#                        circle-overlap area, split at its kinks);
#   cube, annulus        exact: the area of the square footprint inside the
#                        disk of each edge radius.
# Every split is normalized for each leaf, so the totals are conserved exactly.
N_SUB = 8


def ball_sphere_volume(r, R, d):
    """Volume of the intersection of the ball of radius r about the center
    and a sphere of radius R whose center is at distance d (broadcast
    arrays, any length unit).  Lens volume for |R - r| < d < R + r:
    pi (R + r - d)^2 (d^2 + 2 d r - 3 r^2 + 2 d R + 6 r R - 3 R^2) / (12 d)."""
    r, R, d = np.broadcast_arrays(np.asarray(r, float), np.asarray(R, float),
                                  np.asarray(d, float))
    v = np.zeros(r.shape)
    sphere_in = r >= d + R
    ball_in = r <= R - d
    lens = ~sphere_in & ~ball_in & (r > d - R)
    v[sphere_in] = (4.0 / 3.0) * np.pi * R[sphere_in]**3
    v[ball_in] = (4.0 / 3.0) * np.pi * r[ball_in]**3
    rl, Rl, dl = r[lens], R[lens], d[lens]
    v[lens] = (np.pi * (Rl + rl - dl)**2
               * (dl**2 + 2 * dl * rl - 3 * rl**2 + 2 * dl * Rl
                  + 6 * rl * Rl - 3 * Rl**2) / (12.0 * dl))
    return v


def _leaf_geometry(obj, center):
    from mochii_output import leaf_volume_cm3
    xyz = obj.xyz - np.asarray(center, float)[:, None]
    vol = getattr(obj, "vol_cm3", None)
    if vol is None:
        vol = leaf_volume_cm3(obj.size, obj.dist_cm, obj.grid_type)
    return xyz, np.asarray(obj.size, float), obj.grid_type, vol


def shell_sums(obj, totals, edges, center=(0.0, 0.0, 0.0), n_sub=N_SUB,
               chunk=200000):
    """Sum of each leaf total over 3D shells [edges[k], edges[k+1]]
    (code units) about ``center``.  totals: {name: (nleaf,) array}.  Returns
    {name: (nshell,) array}.  Leaves beyond the last edge drop out."""
    xyz, size, gt, _ = _leaf_geometry(obj, center)
    edges = np.asarray(edges, float)
    names = list(totals)
    T = np.stack([np.asarray(totals[n], float) for n in names], axis=1)
    out = np.zeros((edges.size - 1, len(names)))
    n = xyz.shape[1]
    if gt == "clump":
        d = np.sqrt((xyz**2).sum(axis=0))
        R = 0.5 * size
        for c0 in range(0, n, chunk):
            s = slice(c0, c0 + chunk)
            vb = ball_sphere_volume(edges[None, :], R[s, None], d[s, None])
            frac = np.diff(vb, axis=1) / ((4.0 / 3.0) * np.pi
                                          * R[s, None]**3)
            out += frac.T @ T[s]
    else:
        t = (np.arange(n_sub) + 0.5) / n_sub - 0.5
        off = np.stack(np.meshgrid(t, t, t, indexing="ij"), 0).reshape(3, -1)
        cc = max(1, chunk // off.shape[1])
        for c0 in range(0, n, cc):
            s = slice(c0, c0 + cc)
            p = (xyz[:, s, None] + size[None, s, None] * off[:, None, :])
            r = np.sqrt((p**2).sum(axis=0))                 # (nl, nsub^3)
            k = np.searchsorted(edges, r, side="right") - 1
            ok = (k >= 0) & (k < edges.size - 1)
            kk = k[ok]
            for j in range(len(names)):
                w = np.broadcast_to(T[s, j, None] / off.shape[1], r.shape)
                out[:, j] += np.bincount(kk, weights=w[ok],
                                         minlength=edges.size - 1)
    return {nm: out[:, j] for j, nm in enumerate(names)}


def _quadrant_disk_area(x, y, rho):
    """Area of {0 <= X <= x, 0 <= Y <= y, X^2 + Y^2 <= rho^2} (x, y >= 0)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        xm = np.minimum(x, rho)
        xc = np.sqrt(np.maximum(rho**2 - y**2, 0.0))
        x1 = np.minimum(xm, xc)

        def F(X):           # integral of sqrt(rho^2 - X^2) from 0 to X
            q = np.where(rho > 0, np.clip(X / np.where(rho > 0, rho, 1.0),
                                          -1.0, 1.0), 0.0)
            return 0.5 * (X * np.sqrt(np.maximum(rho**2 - X**2, 0.0))
                          + rho**2 * np.arcsin(q))
        return y * x1 + F(xm) - F(x1)


def rectangle_disk_area(u1, u2, v1, v2, rho):
    """Exact area of the rectangle [u1, u2] x [v1, v2] inside the disk of
    radius rho about the origin (broadcast arrays)."""
    def H(x, y):
        return (np.sign(x) * np.sign(y)
                * _quadrant_disk_area(np.abs(x), np.abs(y), rho))
    return H(u2, v2) - H(u1, v2) - H(u2, v1) + H(u1, v1)


def circle_overlap_area(a, rho, s):
    """Area common to a disk of radius a centered at distance s and a disk
    of radius rho about the origin (broadcast arrays)."""
    a, rho, s = np.broadcast_arrays(*(np.asarray(x, float)
                                      for x in (a, rho, s)))
    out = np.zeros(a.shape)
    inner = s <= np.abs(a - rho)
    out[inner] = np.pi * np.minimum(a, rho)[inner]**2
    lens = ~inner & (s < a + rho)
    al, rl, sl = a[lens], rho[lens], s[lens]
    c1 = np.clip((sl**2 + al**2 - rl**2) / (2 * sl * al), -1, 1)
    c2 = np.clip((sl**2 + rl**2 - al**2) / (2 * sl * rl), -1, 1)
    k = np.maximum((-sl + al + rl) * (sl + al - rl) * (sl - al + rl)
                   * (sl + al + rl), 0.0)
    out[lens] = al**2 * np.arccos(c1) + rl**2 * np.arccos(c2) - 0.5 * np.sqrt(k)
    return out


_GL_X, _GL_W = np.polynomial.legendre.leggauss(16)


def sphere_cylinder_fraction(R, s, rho):
    """Fraction of a uniform sphere (radius R, center at projected distance
    s from the axis) inside the cylinder of radius rho about the line of
    sight through the origin: the projected luminosity within rho.

    The volume is the integral over the line-of-sight coordinate
    z = R sin(theta) of the overlap of the circle of radius R cos(theta)
    with the disk rho (circle_overlap_area); theta in [0, pi/2] is split at
    the radii |rho - s| and rho + s, where the overlap has kinks, and each
    piece is integrated by 16-point Gauss-Legendre."""
    R, s, rho = np.broadcast_arrays(*(np.asarray(x, float) for x in (R, s, rho)))
    out = np.where(rho >= s + R, 1.0, 0.0)
    part = (rho > s - R) & (rho < s + R)
    if not part.any():
        return out
    Rp, sp, rp = R[part], s[part], rho[part]
    br = [np.zeros_like(Rp), np.full_like(Rp, 0.5 * np.pi)]
    for a_k in (np.abs(rp - sp), rp + sp):
        br.append(np.arccos(np.clip(a_k / Rp, 0.0, 1.0)))
    br = np.sort(np.stack(br, 0), axis=0)
    vol = np.zeros_like(Rp)
    for k in range(br.shape[0] - 1):
        t0, t1 = br[k], br[k + 1]
        th = 0.5 * (t1 - t0)[None, :] * (_GL_X[:, None] + 1.0) + t0[None, :]
        a = Rp[None, :] * np.cos(th)
        f = circle_overlap_area(a, rp[None, :], sp[None, :]) * a  # dz=R cos
        vol += 0.5 * (t1 - t0) * (_GL_W[:, None] * f).sum(axis=0)
    out[part] = 2.0 * vol / ((4.0 / 3.0) * np.pi * Rp**3)
    return out


def annulus_sums(obj, totals, edges, axis="z", center=(0.0, 0.0, 0.0),
                 chunk=2000000):
    """Sum of each leaf total over annuli of projected radius
    [edges[k], edges[k+1]] (code units) about ``center`` seen along
    ``axis``.  A cube projects as a uniform square: its share of the disk of
    each edge radius is the exact rectangle-disk area.  A clump projects as
    a uniform sphere: its share is sphere_cylinder_fraction.  totals:
    {name: (nleaf,) array}; returns {name: (nann,)}."""
    xyz, size, gt, _ = _leaf_geometry(obj, center)
    ia = "xyz".index(axis)
    iu, iv = [i for i in range(3) if i != ia]
    edges = np.asarray(edges, float)
    names = list(totals)
    T = np.stack([np.asarray(totals[n], float) for n in names], axis=1)
    out = np.zeros((edges.size - 1, len(names)))
    n = xyz.shape[1]
    cc = max(1, chunk // edges.size)
    for c0 in range(0, n, cc):
        sl = slice(c0, c0 + cc)
        u, v, h = xyz[iu, sl, None], xyz[iv, sl, None], 0.5 * size[sl, None]
        rho = edges[None, :]
        if gt == "clump":
            cum = sphere_cylinder_fraction(h, np.sqrt(u**2 + v**2), rho)
        else:
            cum = rectangle_disk_area(u - h, u + h, v - h, v + h,
                                      rho) / (2.0 * h)**2
            # exact 0 and 1 off the edge: a bright leaf inside both radii
            # must not leave a round-off residue in a faint annulus
            far = np.hypot(np.abs(u) + h, np.abs(v) + h)
            near = np.hypot(np.maximum(np.abs(u) - h, 0.0),
                            np.maximum(np.abs(v) - h, 0.0))
            cum = np.where(rho >= far, 1.0, np.where(rho <= near, 0.0, cum))
        out += np.diff(cum, axis=1).T @ T[sl]
    return {nm: out[:, j] for j, nm in enumerate(names)}


PROFILE_LINES = IMAGE_LINES + ("SII6716", "SII6731")
STATE_FIELDS = ("x_HII", "x_HeII", "T_e", "n_e")


def radial_profiles(obj, edges, center=(0.0, 0.0, 0.0), axis="z",
                    extra=None, lines=PROFILE_LINES):
    """3D shell and projected annulus profiles of one run.

    obj: EmisData (lines and state) or RatesData (state only).  edges: radii
    [code units].  extra: {name: (nleaf,) leaf field} volume-averaged like
    the state.  Returns a dict:
      r_edges, r_mid                  [code units]
      V_shell_cm3, V_gas_cm3, gas_frac  geometric shell volume, gas volume in
                                      it, and their ratio
      state[name]                     gas-volume-weighted mean in the shell
      L_shell[line], j_shell[line]    luminosity [erg/s] and luminosity per
                                      shell volume [erg/s/cm^3]
      Te_line[line]                   T_e weighted by the line luminosity
      L_ann[line], I_ann[line]        luminosity [erg/s] and mean specific
                                      intensity [erg/s/cm^2/sr] of the annulus
      check                           [(quantity, shell sum, total, ratio-1)]
    """
    from mochii_output import leaf_volume_cm3
    vol = getattr(obj, "vol_cm3", None)
    if vol is None:
        vol = leaf_volume_cm3(obj.size, obj.dist_cm, obj.grid_type)
    f = obj.fields
    V = vol * (f["n_H"] > 0.0)
    tot = {"V": V}
    for n in STATE_FIELDS:
        if n in f:
            tot["V*" + n] = f[n] * V
    for n, a in (extra or {}).items():
        tot["V*" + n] = np.asarray(a, float) * V
    lum = {}
    if hasattr(obj, "emis"):
        for n in lines:
            if has_line(obj, n):
                lum[n] = sum(obj.emis[b][obj.find_line(b, wl)]
                             for b, wl in LINES[n][1]) * vol
                tot["L:" + n] = lum[n]
                tot["LT:" + n] = lum[n] * f["T_e"]
    s3 = shell_sums(obj, tot, edges, center)
    edges = np.asarray(edges, float)
    dcm = obj.dist_cm
    vsh = (4.0 / 3.0) * np.pi * np.diff(edges**3) * dcm**3
    with np.errstate(invalid="ignore", divide="ignore"):
        out = dict(r_edges=edges, r_mid=0.5 * (edges[1:] + edges[:-1]),
                   V_shell_cm3=vsh, V_gas_cm3=s3["V"],
                   gas_frac=s3["V"] / vsh, state={}, L_shell={}, j_shell={},
                   Te_line={}, L_ann={}, I_ann={}, check=[])
        for k in tot:
            if k.startswith("V*"):
                out["state"][k[2:]] = s3[k] / s3["V"]
        for n in lum:
            out["L_shell"][n] = s3["L:" + n]
            out["j_shell"][n] = s3["L:" + n] / vsh
            out["Te_line"][n] = s3["LT:" + n] / s3["L:" + n]
    out["check"].append(("gas volume [cm^3], shells", s3["V"].sum(),
                         V.sum(), s3["V"].sum() / V.sum() - 1.0))
    if lum:
        a2 = annulus_sums(obj, lum, edges, axis, center)
        aann = np.pi * np.diff(edges**2) * dcm**2
        for n in lum:
            out["L_ann"][n] = a2[n]
            out["I_ann"][n] = a2[n] / (4.0 * np.pi * aann)
            L = lum[n].sum()
            if L > 0:
                out["check"].append((plain(n) + ", shells", s3["L:" + n].sum(),
                                     L, s3["L:" + n].sum() / L - 1.0))
                out["check"].append((plain(n) + ", annuli", a2[n].sum(), L,
                                     a2[n].sum() / L - 1.0))
    return out


def ratio_profile(prof, num, den, mask_frac=MASK_FRAC, mask=None):
    """Ratio of the annulus luminosities (sum of the flux in the annulus,
    not the mean of pixel ratios).  NaN where the mean intensity of the
    masking line (``mask``; by default the one of this ratio in RATIOS, the
    denominator, or the [S II] sum for 6716/6731) is below mask_frac of its
    brightest annulus, the rule of the ratio maps."""
    a, b = prof["L_ann"].get(num), prof["L_ann"].get(den)
    if a is None or b is None:
        return None
    m = mask or dict(((x, y), z) for x, y, z in RATIOS).get((num, den), den)
    I = prof["I_ann"][m]
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((b > 0) & (I >= mask_frac * I.max()), a / b, np.nan)


def print_profile_checks(profiles):
    """The shell and annulus sums against the totals for every run; returns
    the largest |ratio - 1|."""
    worst = 0.0
    for lab, p in profiles:
        for q, s, t, d in p["check"]:
            print(f"{lab:20s} {q:32s} sum {s:.6e}  total {t:.6e}  "
                  f"ratio-1 {d:+.1e}")
            worst = max(worst, abs(d))
    print(f"largest |sum/total - 1| = {worst:.1e}")
    return worst


def uniform_sphere_test(nbin=40, nmc=4000000, seed=1):
    """Unit checks of the profile sums on uniform spheres and cubes.

    Exact references: a sphere of radius 1 at the center against the
    analytic projected profile F(<b) = 1 - (1 - b^2)^(3/2) and the shells
    r^3.  Monte Carlo references (nmc uniform points; the statistical error
    of a bin fraction p is sqrt(p/nmc), printed): a sphere off center
    (annuli and shells), one cube off center (annuli), and a staircase sphere
    of 40^3 cubes (shells, testing the N_SUB^3 sub-cubes).  The staircase
    sphere is also compared with the analytic sphere: that difference is the
    staircase, not the method.  A sphere of 1 pc at the center with a given
    H alpha emissivity goes through radial_profiles to check the units of
    I_ann and j_shell against the analytic values.  Prints and returns {test: (max |bin fraction
    error|, Monte Carlo sigma or 0)}."""
    class _Leaves:
        def __init__(self, xyz, size, gt):
            self.xyz = np.asarray(xyz, float).reshape(3, -1)
            self.size, self.grid_type, self.dist_cm = size, gt, 1.0

    rng = np.random.default_rng(seed)
    one = {"L": np.array([1.0])}
    F = lambda b: 1.0 - (1.0 - np.clip(b, 0, 1)**2)**1.5     # noqa: E731
    e1 = np.linspace(0.0, 1.2, nbin + 1)
    e2 = np.linspace(0.0, 1.8, nbin + 1)
    res = {}
    c0 = _Leaves([0, 0, 0], np.array([2.0]), "clump")
    res["sphere at the center: annuli vs analytic"] = (np.abs(
        annulus_sums(c0, one, e1)["L"] - np.diff(F(e1))).max(), 0.0)
    res["sphere at the center: shells vs r^3"] = (np.abs(
        shell_sums(c0, one, e1)["L"] - np.diff(np.clip(e1, 0, 1)**3)).max(), 0.0)
    off = np.array([0.5, 0.3, 0.2])
    c1 = _Leaves(off, np.array([2.0]), "clump")
    p = rng.uniform(-1, 1, (3, 2 * nmc))
    p = p[:, (p**2).sum(axis=0) < 1.0][:, :nmc] + off[:, None]
    for name, ref, got in (
            ("sphere off center (0.5, 0.3, 0.2): annuli vs Monte Carlo",
             np.histogram(np.hypot(p[0], p[1]), e2)[0] / nmc,
             annulus_sums(c1, one, e2)["L"]),
            ("sphere off center (0.5, 0.3, 0.2): shells vs Monte Carlo",
             np.histogram(np.sqrt((p**2).sum(axis=0)), e2)[0] / nmc,
             shell_sums(c1, one, e2)["L"])):
        res[name] = (np.abs(got - ref).max(), np.sqrt(ref.max() / nmc))
    cube = _Leaves([0.3, -0.2, 0.1], np.array([0.8]), "car")
    q = rng.uniform(-0.4, 0.4, (2, nmc)) + np.array([[0.3], [-0.2]])
    ref = np.histogram(np.hypot(q[0], q[1]), e2)[0] / nmc
    res["cube of edge 0.8 off center: annuli vs Monte Carlo"] = (np.abs(
        annulus_sums(cube, one, e2)["L"] - ref).max(), np.sqrt(ref.max() / nmc))
    t = (np.arange(40) + 0.5) / 20.0 - 1.0
    X = np.stack(np.meshgrid(t, t, t, indexing="ij"), 0).reshape(3, -1)
    X = X[:, (X**2).sum(axis=0) < 1.0]
    st = _Leaves(X, np.full(X.shape[1], 0.05), "car")
    w = {"L": np.full(X.shape[1], 1.0 / X.shape[1])}
    k = max(1, nmc // X.shape[1])
    qq = rng.uniform(-0.025, 0.025, (3, k, X.shape[1])) + X[:, None, :]
    ref = np.histogram(np.sqrt((qq**2).sum(axis=0)).ravel(), e1)[0] / qq[0].size
    res["40^3 staircase sphere: shells vs Monte Carlo"] = (np.abs(
        shell_sums(st, w, e1)["L"] - ref).max(), np.sqrt(ref.max() / qq[0].size))
    res["40^3 staircase sphere: annuli vs analytic sphere (staircase)"] = (
        np.abs(annulus_sums(st, w, e1)["L"] - np.diff(F(e1))).max(), 0.0)
    # physical units through radial_profiles: one uniform sphere of radius
    # R = 1 pc and H alpha emissivity j at the center.  Analytic mean
    # intensity of the annulus [b1, b2]: (j / 4 pi) (4 pi / 3)
    # [(R^2 - b1^2)^(3/2) - (R^2 - b2^2)^(3/2)] / [pi (b2^2 - b1^2)] (R, b in
    # cm), and the shell emissivity j (R/r inside, partial in the last shell).
    DIST_CM = 3.0856775814913674e18                  # cm per pc (DIST_CM)
    j = 1.0e-20                                       # erg/s/cm^3

    class _Emis(_Leaves):
        wl = {"h": np.array([LINES["Ha"][1][0][1]])}

        def __init__(self):
            super().__init__([0, 0, 0], np.array([2.0]), "clump")
            self.dist_cm = DIST_CM
            self.vol_cm3 = np.array([(4.0 / 3.0) * np.pi * DIST_CM**3])
            self.emis = {"h": np.array([[j]])}
            self.fields = {"n_H": np.array([1.0]), "T_e": np.array([1.0e4])}

        def find_line(self, block, wl):
            return 0

    pu = radial_profiles(_Emis(), e1, lines=("Ha",))
    bc = np.clip(e1, 0, 1) * DIST_CM
    Iref = (j / (4 * np.pi) * (4 * np.pi / 3) * np.diff(
        -(DIST_CM**2 - bc**2)**1.5) / (np.pi * np.diff((e1 * DIST_CM)**2)))
    inside = e1[1:] <= 1.0
    res["sphere at the center: I_ann [erg/s/cm^2/sr] vs analytic, "
        "relative"] = (np.abs(pu["I_ann"]["Ha"][inside] / Iref[inside]
                              - 1.0).max(), 0.0)
    res["sphere at the center: j_shell [erg/s/cm^3] vs j inside, "
        "relative"] = (np.abs(pu["j_shell"]["Ha"][inside] / j - 1.0).max(),
                       0.0)
    for name, (err, sig) in res.items():
        print(f"{name:66s} max |error| {err:.1e}" +
              (f"  (MC sigma {sig:.1e})" if sig else ""))
    return res


def _log_ticks(ax):
    """Log axis: small labels on the major and on the minor ticks (matplotlib
    labels the minor ticks when the axis spans less than about a decade)."""
    ax.tick_params(which="both", labelsize=6)


def draw_projected_profiles(profiles, out=None, xlabel="projected radius [pc]",
                            scale=None, suptitle=None, mask_frac=MASK_FRAC,
                            dyn=1.0e10, lines=IMAGE_LINES, ratios=RATIOS):
    """Annulus-mean intrinsic specific intensity of each of ``lines`` (top
    row) and the ``ratios`` of the annulus sums (bottom row, masked as in
    ratio_profile; left out when no run has them); profiles = [(label,
    radial_profiles dict)]; scale: {label: divisor of the radius} (e.g.
    R_S).  The intensity axes span ``dyn`` below the largest value."""
    plt = _setup(out)
    lines = [n for n in lines if any(n in p["L_ann"] for _, p in profiles)]
    ratios = [r for r in ratios
              if any(ratio_profile(p, r[0], r[1], mask=r[2]) is not None
                     for _, p in profiles)]
    ncol = max(len(lines), len(ratios))
    nrow = 2 if ratios else 1
    fig, axs = plt.subplots(nrow, ncol,
                            figsize=(max(2.17 * ncol, 7.5), 2.3 * nrow),
                            constrained_layout=True, squeeze=False)
    for j, n in enumerate(lines):
        ax = axs[0, j]
        for lab, p in profiles:
            if n in p["I_ann"]:
                x = p["r_mid"] / (scale or {}).get(lab, 1.0)
                y = np.where(p["I_ann"][n] > 0, p["I_ann"][n], np.nan)
                ax.semilogy(x, y, label=_text(plt, lab), lw=1)
        top = np.nanmax([np.nanmax(p["I_ann"][n]) for _, p in profiles
                         if n in p["I_ann"]])
        ax.set_ylim(top / dyn, 2.0 * top)
        ax.set_title(LINES[n][0], fontsize=8)
        ax.set_xlabel(xlabel, fontsize=7)
        _log_ticks(ax)
    for ax in axs[0, len(lines):]:
        ax.axis("off")
    axs[0, 0].set_ylabel(r"$\langle I\rangle$ [erg s$^{-1}$ cm$^{-2}$ sr$^{-1}$]",
                         fontsize=7)
    axs[0, 0].legend(fontsize=5.5, frameon=False)
    for j, (a, b, m) in enumerate(ratios):
        ax = axs[1, j]
        for lab, p in profiles:
            r = ratio_profile(p, a, b, mask_frac, mask=m)
            if r is not None:
                ax.semilogy(p["r_mid"] / (scale or {}).get(lab, 1.0), r,
                            lw=1, label=_text(plt, lab))
        ax.set_title(LINES[a][0] + " / " + LINES[b][0], fontsize=7)
        ax.set_xlabel(xlabel, fontsize=7)
        _log_ticks(ax)
    if ratios:
        for ax in axs[1, len(ratios):]:
            ax.axis("off")
    fig.suptitle(suptitle or ("projected radial profiles, intrinsic emission "
                              f"(no attenuation; intensity axes span {dyn:.0e})"
                              + (("; " if ncol >= 5 else ";\n")
                                 + "ratios of the annulus sums, omitted where "
                                 "the masking line is below "
                                 + f"{mask_frac:.0e} of its peak"
                                 if ratios else "")), fontsize=8)
    if out is not None:
        fig.savefig(out, dpi=170)
    return fig


def draw_shell_profiles(profiles, out=None, xlabel="r [pc]", scale=None,
                        extra=None, suptitle=None, lines=IMAGE_LINES):
    """3D shell profiles: gas fraction, x_HII, x_HeII, T_e (gas volume and
    H alpha luminosity weighted), n_e, and the emissivity of each of
    ``lines`` per shell volume.  extra: [(state name, axis label)] drawn in added panels
    (e.g. the transmission)."""
    plt = _setup(out)
    extra = extra or []
    has_lines = any(p["j_shell"] for _, p in profiles)
    npan = 5 + len(extra) + (1 if has_lines else 0)
    ncol = 4
    nrow = int(np.ceil(npan / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(11.0, 2.6 * nrow + 0.4),
                            constrained_layout=True, squeeze=False)
    axs = axs.ravel()
    panels = [("gas_frac", "gas volume / shell volume", False),
              ("x_HII", r"$x_{\rm HII}$", False),
              ("x_HeII", r"$x_{\rm HeII}$", False),
              ("T_e", r"$T_e$ [K]", False),
              ("n_e", r"$n_e$ [cm$^{-3}$]", True)]
    panels += [(n, lab, False) for n, lab in extra]
    for i, (key, lab, logy) in enumerate(panels):
        ax = axs[i]
        for c, (rl, p) in enumerate(profiles):
            x = p["r_mid"] / (scale or {}).get(rl, 1.0)
            y = p["gas_frac"] if key == "gas_frac" else p["state"].get(key)
            if y is None:
                continue
            h, = ax.plot(x, y, lw=1, label=_text(plt, rl))
            if key == "T_e" and "Ha" in p["Te_line"]:
                ax.plot(x, p["Te_line"]["Ha"], lw=0.8, ls="--",
                        color=h.get_color())
        if logy:
            ax.set_yscale("log")
            _log_ticks(ax)
        else:
            ax.ticklabel_format(axis="y", useOffset=False, style="plain")
            lo, hi = ax.get_ylim()
            if hi - lo < 1e-3 * max(abs(hi), abs(lo)):    # a constant (fixed T_e)
                c = 0.5 * (hi + lo)
                ax.set_ylim(c - 0.01 * abs(c), c + 0.01 * abs(c))
        ax.set_ylabel(lab, fontsize=7)
        ax.tick_params(labelsize=6)
        ax.set_xlabel(xlabel, fontsize=7)
        if key == "T_e":
            ax.set_title(r"solid: gas volume weighted; dashed: H$\alpha$ "
                         "weighted", fontsize=6)
    axs[0].legend(fontsize=5.5, frameon=False)
    i = len(panels)
    if has_lines:
        ax = axs[i]
        styles = ("-", "--", ":", "-.", (0, (5, 1, 1, 1, 1, 1)),
                  (0, (1, 3)))
        for c, (rl, p) in enumerate(profiles):
            for j, n in enumerate(lines):
                if n in p["j_shell"]:
                    y = np.where(p["j_shell"][n] > 0, p["j_shell"][n], np.nan)
                    ax.semilogy(p["r_mid"] / (scale or {}).get(rl, 1.0), y,
                                lw=0.9, ls=styles[c % len(styles)], color=f"C{j}",
                                label=LINES[n][0] if c == 0 else None)
        ax.set_ylabel(r"$L$/shell volume [erg s$^{-1}$ cm$^{-3}$]", fontsize=7)
        ax.set_xlabel(xlabel, fontsize=7)
        _log_ticks(ax)
        ax.legend(fontsize=5, frameon=False, ncol=2)
        ax.set_title("line styles: runs in legend order", fontsize=6)
        i += 1
    for ax in axs[i:]:
        ax.axis("off")
    fig.suptitle(suptitle or ("3D shell profiles about the center" +
                              ("; lines: intrinsic emission" if has_lines
                               else "")), fontsize=8)
    if out is not None:
        fig.savefig(out, dpi=170)
    return fig


def half_light_radius(prof, name):
    """Projected radius holding half of the line luminosity (linear
    interpolation of the cumulative annulus sums); NaN without the line."""
    L = prof["L_ann"].get(name)
    if L is None or L.sum() <= 0:
        return np.nan
    c = np.concatenate([[0.0], np.cumsum(L)]) / L.sum()
    return float(np.interp(0.5, c, prof["r_edges"]))


def state_crossing(prof, name="x_HII", level=0.5):
    """Smallest shell-center radius beyond the maximum where the shell mean
    of ``name`` drops below ``level`` (linear interpolation); NaN if never."""
    y, x = prof["state"].get(name), prof["r_mid"]
    if y is None:
        return np.nan
    ok = np.isfinite(y)
    y, x = y[ok], x[ok]
    i0 = int(np.argmax(y))
    for i in range(i0, y.size - 1):
        if y[i] >= level > y[i + 1]:
            return float(x[i] + (y[i] - level) / (y[i] - y[i + 1])
                         * (x[i + 1] - x[i]))
    return np.nan


def print_profile_summary(profiles, radii, scale=None):
    """For each run: the radius where the shell mean x_HII drops below 0.5,
    the projected half-light radius of each line, and at each radius in
    ``radii`` (in units of ``scale[label]`` when given) the shell state, any
    extra shell means, and the annulus line ratios of the bin that contains
    it.  Radii are printed in pc, followed by r / scale[label] when given."""
    def rad(r, sc):
        return f"{r:.3f}" + (f" ({r / sc:.3f} R_S)" if scale else "")
    for lab, p in profiles:
        sc = (scale or {}).get(lab, 1.0)
        hl = {plain(n): half_light_radius(p, n) for n in IMAGE_LINES
              if n in p["L_ann"]}
        rc = state_crossing(p)
        print(f"{lab}: " + (f"shell mean x_HII drops below 0.5 at r = "
                            f"{rad(rc, sc)}" if np.isfinite(rc) else
                            "shell mean x_HII does not drop below 0.5 "
                            "outward") +
              ("; projected half-light radius: " + ", ".join(
                  f"{k} {rad(v, sc)}" for k, v in hl.items()) if hl else ""))
        st = p["state"]
        more = [k for k in st if k not in STATE_FIELDS]
        for r in radii:
            k = int(np.clip(np.searchsorted(p["r_edges"], r * sc) - 1, 0,
                            p["r_mid"].size - 1))
            txt = (f"   bin {p['r_edges'][k]:.3f}-{p['r_edges'][k + 1]:.3f}: "
                   f"gas {p['gas_frac'][k]:.3f}, x_HII {st['x_HII'][k]:.3f}, "
                   f"T_e {st['T_e'][k]:.0f}, n_e {st['n_e'][k]:.4g}")
            txt += "".join(f", {m} {st[m][k]:.3g}" for m in more)
            for a, b, _ in RATIOS:
                rr = ratio_profile(p, a, b)
                if rr is not None:
                    txt += f"; {plain(a)}/{plain(b)} {rr[k]:.3g}"
            print(txt)


def draw_profile_files(profiles, prefix, out_dir=None, scale=None, suffix="",
                       xlabel="[pc]", extra=None, lines=IMAGE_LINES,
                       ratios=RATIOS):
    """The projected profiles of ``lines`` and ``ratios`` (when the runs
    carry lines; draw_projected_profiles) and the shell profiles with the
    emissivities of ``lines``; writes {prefix}_projected_profiles{suffix}.png and
    {prefix}_radial_profiles{suffix}.png into out_dir when given.  Returns
    the two figures (the first is None without lines)."""
    import os
    o1 = o2 = None
    if out_dir is not None:
        o1 = os.path.join(out_dir, f"{prefix}_projected_profiles{suffix}.png")
        o2 = os.path.join(out_dir, f"{prefix}_radial_profiles{suffix}.png")
    has_lines = any(p["L_ann"] for _, p in profiles)
    f1 = (draw_projected_profiles(profiles, out=o1, scale=scale,
                                  xlabel="projected radius " + xlabel,
                                  lines=lines, ratios=ratios)
          if has_lines else None)
    f2 = draw_shell_profiles(profiles, out=o2, scale=scale,
                             xlabel="r " + xlabel, extra=extra, lines=lines)
    return f1, f2
