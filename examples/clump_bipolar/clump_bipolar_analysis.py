#!/usr/bin/env python3
"""Clumps in a bicone against an isotropic population: images and escape.

Functions shared by clump_bipolar.ipynb and plot_clump_bipolar.py.

Code output used:
  <run>.log            the LEDGER block of the last pass ('[imaging pass
                       (peel-off)]'): stellar photons emitted and escaping
                       [s^-1] (absorption_ledger, src/ion_score_mod.f90);
  <run>_image.h5       peel-off images direct_ion_obs<k> (ionizing band,
                       stellar + diffuse, attenuated) [erg/s/cm^2/sr],
                       observer 1 at the pole (+z), 2 at the equator (+x);
  <run>_emis.h5        H-beta emissivity of every clump [erg/s/cm^3]
                       (tools/python/mochii_output.py, EmisData);
  <run>_clumps.h5      the realized population;
  <run>_directions_*   the 162-observer run: direct_ion_obs<k> and
                       direc0_ion_obs<k> (3 x 3 pixels of 1e-4 deg about
                       the star); direct/direc0 of the central pixel is the
                       stellar transmission along that direction.

The code has no line peel-off: the H-beta images here are projections of
the code's clump emissivities with EmisData.line_map (each clump a uniform
sphere, specific intensity j/(4 pi) times the chord; the clump luminosity
is conserved), exact for an optically thin line in a dust-free medium.
"""
import os
import re
import sys

import h5py
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools", "python"))
RUNS = ["bipolar", "isotropic"]
CONE_DEG = 40.0


# --------------------------------------------------------------------------
# code output
# --------------------------------------------------------------------------
def read_last_ledger(logfile):
    """Rows of the last LEDGER block of a log: {source: dict} [s^-1]."""
    names = ["emitted", "H0", "He0", "He+", "metals", "dust", "escaped",
             "lost", "roulette"]
    blocks, cur = [], None
    with open(logfile) as f:
        for line in f:
            if line.startswith(" LEDGER: source"):
                cur = {"label": line.rstrip().split("[")[-1].rstrip("]")}
                blocks.append(cur)
            elif line.startswith(" LEDGER: ") and cur is not None:
                # fixed width (a8, 9es12.4e3)
                cur[line[9:17].strip()] = dict(zip(
                    names, [float(line[17 + 12 * j:29 + 12 * j])
                            for j in range(9)]))
    if not blocks:
        raise RuntimeError("no LEDGER block in " + logfile)
    return blocks[-1]


def run_summary(base):
    """Iterations, convergence and wall time [s] from <base>.log."""
    out = dict(iterations=None, wall_s=None)
    with open(os.path.join(HERE, base + ".log")) as f:
        for line in f:
            m = re.search(r"converged after\s+(\d+) iterations", line)
            if m:
                out["iterations"] = int(m.group(1))
            if line.startswith("WALL"):
                out["wall_s"] = float(line.split()[1])
    out["converged"] = out["iterations"] is not None
    return out


def stellar_escape(base):
    """Stellar escape fraction and the absorbed shares of the last pass."""
    led = read_last_ledger(os.path.join(HERE, base + ".log"))
    s = led["star"]
    return dict(f_star=s["escaped"] / s["emitted"], Q=s["emitted"],
                label=led["label"],
                f_dif=sum(v["escaped"] for k, v in led.items()
                          if k.startswith("dif")) / s["emitted"],
                absorbed_H=s["H0"] / s["emitted"])


def read_population(base):
    with h5py.File(os.path.join(HERE, base + "_clumps.h5"), "r") as f:
        g = f["CLUMPS"]
        xyz = np.array([g["X"][()], g["Y"][()], g["Z"][()]])
        r = np.array(g["R_CLUMP"][()])
        keys = {k: np.ravel(g.attrs[k])[0] for k in g.attrs}
    return xyz, r, keys


def read_image(base, name, obs):
    with h5py.File(os.path.join(HERE, base + "_image.h5"), "r") as f:
        d = f[f"{name}_obs{obs}"]
        img = np.array(d["data"][()])
        attrs = {k: np.ravel(d.attrs[k])[0] for k in d.attrs}
    return img, attrs


# --------------------------------------------------------------------------
# geometry of the realized population
# --------------------------------------------------------------------------
def fibonacci_directions(n):
    i = np.arange(n) + 0.5
    mu = 1.0 - 2.0 * i / n
    phi = np.pi * (1.0 + 5.0**0.5) * i
    s = np.sqrt(1.0 - mu * mu)
    return np.column_stack([s * np.cos(phi), s * np.sin(phi), mu])


def covered_count(xyz, r, dirs):
    """Number of clumps whose cone (seen from the origin) holds each
    direction."""
    d = np.sqrt((xyz**2).sum(axis=0))
    u = (xyz / d).T
    theta = np.arcsin(np.minimum(r / d, 1.0))
    cos_t = np.cos(theta)
    tree = cKDTree(u)
    rq = 2.0 * np.sin(0.5 * theta.max()) * (1.0 + 1e-12)
    cnt = np.zeros(len(dirs), dtype=np.int32)
    for j, cand in enumerate(tree.query_ball_point(dirs, rq)):
        if cand:
            c = np.asarray(cand)
            cnt[j] = np.count_nonzero(u[c] @ dirs[j] >= cos_t[c])
    return cnt


def uncovered_by_polar_angle(base, nbin=18, ndir=2_000_000):
    """Uncovered fraction of the sky in bins of cos(theta) (uniform in
    (-1, 1), so equal solid angle), and over the whole sky."""
    xyz, r, _ = read_population(base)
    dirs = fibonacci_directions(ndir)
    free = covered_count(xyz, r, dirs) == 0
    edges = np.linspace(-1.0, 1.0, nbin + 1)
    k = np.clip(np.digitize(dirs[:, 2], edges) - 1, 0, nbin - 1)
    f = np.array([free[k == i].mean() for i in range(nbin)])
    return 0.5 * (edges[1:] + edges[:-1]), f, free.mean()


def directions_of_run(base):
    """Observer directions of <base>_directions.in (unit vectors, (n, 3))."""
    txt = open(os.path.join(HERE, base + "_directions.in")).read()
    comp = []
    for key in ("obsx", "obsy", "obsz"):
        m = re.search(r"par%" + key + r"\s*=\s*([-0-9.,\s]+?)\n\s*par%", txt)
        comp.append(np.array([float(v) for v in m.group(1).split(",")]))
    v = np.column_stack(comp)
    return v / np.linalg.norm(v, axis=1)[:, None]


def code_transmission(base):
    """Stellar transmission toward each observer of the directions run:
    direct/direc0 of the central pixel."""
    dirs = directions_of_run(base)
    t = np.empty(len(dirs))
    with h5py.File(os.path.join(HERE, base + "_directions_image.h5"),
                   "r") as f:
        for k in range(len(dirs)):
            a = f[f"direct_ion_obs{k + 1}"]["data"][()]
            b = f[f"direc0_ion_obs{k + 1}"]["data"][()]
            t[k] = a[1, 1] / b[1, 1]
    return dirs, t


# --------------------------------------------------------------------------
# projected H-beta images
# --------------------------------------------------------------------------
def hbeta_map(base, axis, npix=257, half=4.0):
    """H-beta specific intensity [erg/s/cm^2/sr] seen along +axis
    ('z': image plane (x, y); 'x': image plane (y, z)), from
    EmisData.line_map (each clump a uniform sphere, its luminosity
    conserved).  Returns the map indexed [v, u] (rows the second image
    axis), its extent [code length], L(H beta) from the emissivities [erg/s]
    and the pixel width [code length]."""
    from mochii_output import EmisData
    e = EmisData(os.path.join(HERE, base + "_emis.h5"))
    img, ext = e.line_map("h", 4861., axis=axis, npix=npix,
                          bounds=(-half, half), unit="intensity")
    return img.T, ext, e.line_luminosity("h", 4861.), 2 * half / npix


# --------------------------------------------------------------------------
# table and figure
# --------------------------------------------------------------------------
def measurement_rows(ndir=2_000_000):
    rows = []
    for b in RUNS:
        e = stellar_escape(b)
        mu, f_bin, f_all = uncovered_by_polar_angle(b, ndir=ndir)
        xyz, r, keys = read_population(b)
        d = np.sqrt((xyz**2).sum(axis=0))
        so = np.sum(0.5 * (1 - np.sqrt(1 - (r / d)**2)))
        rows.append(dict(run=b, N=len(r), F_VOL=float(keys["F_VOL"]),
                         sum_omega=so, f_unc=f_all, mu=mu, f_bin=f_bin,
                         **e, **run_summary(b),
                         **packet_keywords(os.path.join(HERE, b + "_rates.h5"))))
    return rows


def print_rows(rows):
    for w in rows:
        print(f"{w['run']:10s} N={w['N']}  F_VOL={w['F_VOL']:.4f}  "
              f"sum Omega/4pi={w['sum_omega']:.4f}  f_star={w['f_star']:.5f}"
              f"  uncovered sky={w['f_unc']:.5f}  f_dif={w['f_dif']:.1e}  "
              f"[{w['label']}], {w['iterations']} iterations, "
              f"{w['wall_s']:.0f} s, diffuse packets {w['diffuse_packets']}, "
              f"QMCSEED {w['QMCSEED']}")
        print("   uncovered by cos(theta) bin: " +
              " ".join(f"{v:.3f}" for v in w["f_bin"]))


def draw_images(out=None):
    """Rows: bipolar, isotropic; columns: ionizing band (code peel-off)
    toward the pole and the equator, H-beta projection toward the pole and
    the equator."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    plt.rcParams.update({"text.usetex": True, "font.family": "serif",
                         "font.size": 9})
    fig, axs = plt.subplots(2, 4, figsize=(7.6, 4.1), constrained_layout=True)
    for i, b in enumerate(RUNS):
        for k, (obs, lab) in enumerate(((1, "pole"), (2, "equator"))):
            img, at = read_image(b, "direct_ion", obs)
            # image frame: nxim pixels of DXIM deg at the distance DIST
            hw = 0.5 * img.shape[0] * np.radians(at["DXIM"]) * at["DIST"]
            ext = (-hw, hw, -hw, hw)
            pos = img[img > 0]
            vmin = np.percentile(pos, 5) if pos.size else 1e-30
            ax = axs[i, k]
            im = ax.imshow(np.where(img > 0, img, vmin).T, origin="lower",
                           extent=ext, cmap="magma",
                           norm=LogNorm(vmin=vmin, vmax=np.percentile(pos, 99.9)))
            ax.set_title(f"{b}, ionizing band, {lab}", fontsize=7)
        for k, (axis, lab) in enumerate((("z", "pole"), ("x", "equator"))):
            sb, ex, _, _ = hbeta_map(b, axis)
            pos = sb[sb > 0]
            ax = axs[i, 2 + k]
            ax.imshow(np.where(sb > 0, sb, pos.min()), origin="lower",
                      extent=ex, cmap="viridis",
                      norm=LogNorm(vmin=np.percentile(pos, 2),
                                   vmax=pos.max()))
            ax.set_title(r"{0}, H$\beta$, {1}".format(b, lab), fontsize=7)
    for ax in axs.ravel():
        ax.set_xlim(-4.2, 4.2)
        ax.set_ylim(-4.2, 4.2)
        ax.set_xticks([-4, 0, 4])
        ax.set_yticks([-4, 0, 4])
        ax.tick_params(labelsize=7)
    for ax in axs[1]:
        ax.set_xlabel("[pc]", fontsize=7)
    if out is not None:
        fig.savefig(out, dpi=200)
    return fig


def draw_escape(rows, out=None):
    """Uncovered sky against cos(theta) (realized populations), the code's
    transmission along the 162 directions, and the totals."""
    import matplotlib.pyplot as plt
    plt.rcParams.update({"text.usetex": True, "font.family": "serif",
                         "font.size": 10})
    fig, ax = plt.subplots(figsize=(4.6, 3.2), constrained_layout=True)
    for w, col in zip(rows, ("C3", "C0")):
        ax.step(np.r_[w["mu"] - 1 / len(w["mu"]), 1.0],
                np.r_[w["f_bin"], w["f_bin"][-1]], where="post", color=col,
                label=w["run"] + r": uncovered sky (realized)")
        path = os.path.join(HERE, w["run"] + "_directions_image.h5")
        if os.path.exists(path):
            dirs, t = code_transmission(w["run"])
            mu = np.round(dirs[:, 2], 6)
            um = np.unique(mu)
            ax.plot(um, [t[mu == m].mean() for m in um], "o", ms=3.5,
                    mfc="none", color=col,
                    label=w["run"] + r": MoCHII, mean of 9 azimuths")
        ax.axhline(w["f_star"], color=col, ls=":", lw=0.8)
    c = np.cos(np.radians(CONE_DEG))
    for s in (-c, c):
        ax.axvline(s, color="0.6", lw=0.5, ls="--")
    ax.set_xlabel(r"$\cos\theta$ (direction from the star)")
    ax.set_ylabel(r"stellar escape fraction")
    ax.set_ylim(0, 1.05)
    ax.set_xlim(-1, 1)
    ax.legend(fontsize=6.5, frameon=False, loc="lower center")
    if out is not None:
        fig.savefig(out, dpi=200)
    return fig


def observer_luminosity(base):
    """Apparent ionizing luminosity 4 pi D^2 int I dOmega toward the pole
    and the equator, in units of the stellar band luminosity, and the
    number of clumps on the line from the star to each observer."""
    PC_CM = 3.0856775814913673e18
    xyz, r, _ = read_population(base)
    cnt = covered_count(xyz, r, np.array([[0, 0, 1.0], [1.0, 0, 0]]))
    L = float(re.search(r"par%luminosity\s*=\s*([0-9.eE+-]+)",
                        open(os.path.join(HERE, base + ".in")).read())
              .group(1))
    out = []
    for obs in (1, 2):
        img, at = read_image(base, "direct_ion", obs)
        om = np.radians(at["DXIM"])**2
        D = at["DIST"] * PC_CM
        out.append((img.sum() * om * 4 * np.pi * D**2 / L, int(cnt[obs - 1])))
    return out


def direction_run_summary(base):
    """Wall time and packet keywords of <base>_directions."""
    return dict(**run_summary(base + "_directions"),
                **packet_keywords(os.path.join(HERE, base + "_directions_rates.h5")))


def direction_check(base):
    """The code's stellar transmission toward the 162 observers against
    the cone test of the realized population."""
    dirs, t = code_transmission(base)
    xyz, r, _ = read_population(base)
    free = covered_count(xyz, r, dirs) == 0
    return dict(n=len(t), free=int(free.sum()),
                mismatch=int(np.sum(free != (t > 0.5))),
                min_t_free=float(t[free].min()),
                max_t_covered=float(t[~free].max()),
                f_dirs_code=float(t.mean()), f_dirs_geo=float(free.mean()),
                f_star_run=stellar_escape(base + "_directions")["f_star"])


def packet_keywords(rates_path):
    """Packet counts and the Sobol scramble of a run: nphotons (stellar or
    external packets) and QMCSEED from the rates file; the diffuse packets
    of the last pass from the last 'diffuse field: L = ..., N packets' line
    of the log next to it (<base>.log).  The rates keyword NLEAFEM carries
    that count only with diffuse_launch = 'absorption_reemission'
    (src/gas_rates_mod.f90), so it is absent here."""
    import h5py as _h5
    with _h5.File(rates_path, "r") as f:
        a = f["Gamma_HI"].attrs
        get = lambda k: (np.ravel(a[k])[0] if k in a else None)
        out = dict(nphotons=get("nphotons"), NLEAFEM=get("NLEAFEM"),
                   QMCSEED=get("QMCSEED"))
    log = rates_path[:-len("_rates.h5")] + ".log"
    out["diffuse_packets"] = None
    if os.path.exists(log):
        with open(log) as f:
            for line in f:
                if "diffuse field: L =" in line:
                    out["diffuse_packets"] = int(line.split(",")[-1].split()[0])
    return out


# --------------------------------------------------------------------------
# line images and line-ratio maps (intrinsic emission)
# --------------------------------------------------------------------------
LINE_RUNS = [("bipolar", "bipolar"), ("isotropic", "isotropic")]
# seen along +x (the equator): image plane (y, z), the cone axis vertical
LINE_STYLE = dict(dyn=1.0e4, mask_frac=1.0e-3)   # image range, ratio mask
LINE_VIEW = dict(axis="x", npix=256, bounds=(-4.2, 4.2))


def emission_line_images():
    """Intrinsic specific-intensity images of H alpha, H beta, [N II],
    [S II], [O II], [O III] of LINE_RUNS (tools/python/line_maps.py, built
    on EmisData.line_map) and the check of each image's luminosity against
    EmisData.line_luminosity.  Returns (images, checks)."""
    import line_maps
    return line_maps.load_runs(
        [(lab, os.path.join(HERE, b + "_emis.h5")) for lab, b in LINE_RUNS],
        **LINE_VIEW)


def draw_emission_line_images(images, out_dir=None):
    """Writes clump_bipolar_line_images.png (line images) and clump_bipolar_line_ratio_maps.png
    (ratio maps) into out_dir when given; returns the two figures."""
    import line_maps
    o1 = o2 = None
    if out_dir is not None:
        o1 = os.path.join(out_dir, "clump_bipolar_line_images.png")
        o2 = os.path.join(out_dir, "clump_bipolar_line_ratio_maps.png")
    return (line_maps.draw_line_images(images, out=o1,
                                       dyn=LINE_STYLE["dyn"]),
            line_maps.draw_ratio_maps(images, out=o2,
                                      mask_frac=LINE_STYLE["mask_frac"]))


# --------------------------------------------------------------------------
# radial profiles about the star (tools/python/line_maps.py)
# --------------------------------------------------------------------------
# Only the isotropic population: the bicone is not symmetric about the star,
# so an average over the azimuth or over shells would mix the cones and the
# empty equatorial zone.
PROFILE_RUNS = [("isotropic", "isotropic")]
PROFILE_EDGES = np.linspace(0.0, 4.0, 61)       # pc; the star at the origin


def radial_profile_set():
    """Projected (annuli, seen along +x) and 3D (shells) profiles of the
    isotropic run about the star."""
    from mochii_output import EmisData
    import line_maps
    return [(lab, line_maps.radial_profiles(
        EmisData(os.path.join(HERE, b + "_emis.h5")), PROFILE_EDGES,
        axis="x")) for lab, b in PROFILE_RUNS]


def draw_radial_profile_set(profiles, out_dir=None, scale=None, suffix="",
                            xlabel="[pc]", extra=None):
    """line_maps.draw_profile_files with the prefix clump_bipolar: writes
    clump_bipolar_projected_profiles{suffix}.png and
    clump_bipolar_radial_profiles{suffix}.png into out_dir when given."""
    import line_maps
    return line_maps.draw_profile_files(
        profiles, "clump_bipolar", out_dir, scale, suffix, xlabel, extra)
