#!/usr/bin/env python3
"""Escape of ionizing photons through dense clumps: measurement and geometry.

Functions shared by clump_escape.ipynb and plot_clump_escape.py.

The code side.  With absorption_ledger = .true. every transport pass prints
a table (lines starting with "LEDGER:") that gives, for each source channel
(the stellar ionizing band 'star', the diffuse channels 'dif1 HI' ... and
the stellar band below 13.6 eV 'star FUV'), the photons emitted and those
escaping [s^-1] (ion_score_mod::ion_score_report_ledger; escaped = the
direct transmission e^-tau_edge of every packet whose edge walk was not lost
plus the weight of every dust-scattered flight that leaves the sphere).  The
block labeled [final pass] is the transport in the written state.  The
escape fraction of the stellar ionizing photons is escaped/emitted of the
'star' row; the photons of the diffuse channels that escape are the rows
'dif1 HI' ... (they are secondary photons: their sum over the stellar
emission is what recombination adds to the escaping ionizing photons).

The geometry side.  From the realized population (<base>_clumps.h5, written
by save_clump_info) the fraction of the sky, seen from the source at the
origin, that no clump covers: clump i covers the cone of directions within
theta_i = arcsin(r_i/d_i) of its center direction, and the uncovered
fraction is 1 - |union of the cones|/4pi.  It is evaluated on a spherical
Fibonacci lattice of directions (equal-area, deterministic).  It is compared
with exp(-f_cov) (independent placement: the number of clumps on a radial
line is Poisson) and with exp(-sum Omega_i/4pi) (the Poisson law with the
realized mean).
"""
import os
import sys
import re

import h5py
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools", "python"))


# --------------------------------------------------------------------------
# code output
# --------------------------------------------------------------------------
def read_ledger(logfile, label="final pass"):
    """Ledger rows of the block with the given label from a run log.

    Returns {source name: dict(emitted, H0, He0, He+, metals, dust,
    escaped, lost, roulette)} in photons/s.
    """
    names = ["emitted", "H0", "He0", "He+", "metals", "dust", "escaped",
             "lost", "roulette"]
    rows, inblock = {}, False
    with open(logfile) as f:
        for line in f:
            if line.startswith(" LEDGER: source"):
                inblock = line.rstrip().endswith("[" + label + "]")
                if inblock:
                    rows = {}
                continue
            if inblock and line.startswith(" LEDGER: "):
                src = line[9:17].strip()
                # fixed width (a8, 9es12.4e3): a negative roulette term
                # can touch the field before it
                vals = [float(line[17 + 12 * j:29 + 12 * j])
                        for j in range(9)]
                rows[src] = dict(zip(names, vals))
            elif inblock and rows:
                inblock = False
    if not rows:
        raise RuntimeError(f"no ledger block [{label}] in {logfile}")
    return rows


def escape_fractions(logfile):
    """Stellar-band escape fractions from the final-pass ledger.

    f_star: escaped/emitted of the stellar ionizing photons; f_diffuse: the
    escaping photons of the ionizing diffuse channels over the stellar
    emission; f_total = f_star + f_diffuse.
    """
    led = read_ledger(logfile)
    q = led["star"]["emitted"]
    f_star = led["star"]["escaped"] / q
    f_dif = sum(v["escaped"] for k, v in led.items()
                if k.startswith("dif")) / q
    absorbed = {a: led["star"][a] / q
                for a in ("H0", "He0", "He+", "metals", "dust")}
    return dict(Q=q, f_star=f_star, f_diffuse=f_dif,
                f_total=f_star + f_dif, absorbed=absorbed, ledger=led)


def run_summary(logfile):
    """Convergence line, iterations and wall time [s] from a run log."""
    conv, wall = None, None
    with open(logfile) as f:
        for line in f:
            m = re.search(r"converged after\s+(\d+) iterations", line)
            if m:
                conv = int(m.group(1))
            m = re.match(r"WALL ([\d.]+) s", line)
            if m:
                wall = float(m.group(1))
    return dict(iterations=conv, converged=conv is not None, wall_s=wall)


# --------------------------------------------------------------------------
# geometry of the realized population
# --------------------------------------------------------------------------
def read_population(path):
    """Centers (3, n), radii (n) [code length] and the table keywords."""
    with h5py.File(path, "r") as f:
        g = f[list(f.keys())[0]]
        xyz = np.array([g["X"][()], g["Y"][()], g["Z"][()]])
        r = np.array(g["R_CLUMP"][()])
        keys = {k: g.attrs[k] for k in g.attrs}
    return xyz, r, keys


def fibonacci_directions(n):
    """n unit vectors (n, 3) of the spherical Fibonacci lattice."""
    i = np.arange(n) + 0.5
    mu = 1.0 - 2.0 * i / n
    phi = np.pi * (1.0 + 5.0**0.5) * i
    s = np.sqrt(1.0 - mu * mu)
    return np.column_stack([s * np.cos(phi), s * np.sin(phi), mu])


def covered_count(xyz, r, dirs, chunk=500000):
    """Number of clumps whose cone contains each direction (n_dir)."""
    d = np.sqrt((xyz**2).sum(axis=0))
    u = (xyz / d).T
    theta = np.arcsin(np.minimum(r / d, 1.0))
    cos_t = np.cos(theta)
    tree = cKDTree(u)
    # chord between unit vectors at the largest cone half-angle
    rq = 2.0 * np.sin(0.5 * theta.max()) * (1.0 + 1e-12)
    count = np.zeros(len(dirs), dtype=np.int32)
    for k in range(0, len(dirs), chunk):
        sub = dirs[k:k + chunk]
        for j, cand in enumerate(tree.query_ball_point(sub, rq)):
            if cand:
                c = np.asarray(cand)
                count[k + j] = np.count_nonzero(u[c] @ sub[j] >= cos_t[c])
    return count


def uncovered_fraction(xyz, r, ndir=2_000_000):
    """Fraction of directions from the origin that meet no clump, and the
    mean number of clumps met (the lattice estimate of sum Omega_i/4pi)."""
    cnt = covered_count(xyz, r, fibonacci_directions(ndir))
    return np.mean(cnt == 0), cnt.mean(), cnt


def sum_solid_angle(xyz, r):
    """sum_i Omega_i / 4pi, exact for each sphere seen from the origin."""
    d = np.sqrt((xyz**2).sum(axis=0))
    return np.sum(0.5 * (1.0 - np.sqrt(1.0 - (r / d)**2)))


# --------------------------------------------------------------------------
# reference placements (constant radius and number law, as in the inputs)
# --------------------------------------------------------------------------
def _radial_proposals(rng, n, rmin, rmax, rc):
    """n admissible centers: uniform in the shell volume, wholly inside."""
    out = []
    while len(out) < n:
        m = 2 * (n - len(out)) + 16
        d = (rmin**3 + rng.random(m) * (rmax**3 - rmin**3))**(1.0 / 3.0)
        ok = (d + rc <= rmax) & ((rmin <= 0) | (d - rc >= rmin))
        mu = 2.0 * rng.random(m) - 1.0
        phi = 2.0 * np.pi * rng.random(m)
        s = np.sqrt(1.0 - mu * mu)
        p = np.column_stack([d * s * np.cos(phi), d * s * np.sin(phi),
                             d * mu])[ok]
        out.extend(p[: n - len(out)])
    return np.array(out).T


def independent_population(n, rmin, rmax, rc, seed):
    """Centers drawn like the code's proposals, overlaps allowed."""
    return _radial_proposals(np.random.default_rng(seed), n, rmin, rmax, rc)


def rsa_population(n, rmin, rmax, rc, seed, batch=4096):
    """Random sequential addition of n equal spheres (the code's rule, its
    own random stream): proposals as above, rejected if they overlap an
    accepted sphere."""
    rng = np.random.default_rng(seed)
    acc = np.empty((n, 3))
    k = 0
    while k < n:
        prop = _radial_proposals(rng, batch, rmin, rmax, rc).T
        for p in prop:
            if k and np.any(((acc[:k] - p)**2).sum(axis=1) < (2 * rc)**2):
                continue
            acc[k] = p
            k += 1
            if k == n:
                break
    return acc.T


def reference_uncovered(n, rmin, rmax, rc, seeds, kind, ndir=1_000_000):
    """Uncovered fraction of reference placements, one value per seed."""
    gen = rsa_population if kind == "rsa" else independent_population
    out = []
    for s in seeds:
        xyz = gen(n, rmin, rmax, rc, s)
        out.append(uncovered_fraction(xyz, np.full(n, rc), ndir)[0])
    return np.array(out)


# --------------------------------------------------------------------------
# single-zone clump state
# --------------------------------------------------------------------------
def clump_states(rates_path):
    """Distance, radius, x_HII, T_e, Tau_LyEdge of each clump."""
    from mochii_output import RatesData
    r = RatesData(rates_path)
    d = np.sqrt((r.xyz**2).sum(axis=0))
    return dict(d=d, rc=0.5 * r.size, x_HII=r.fields["x_HII"],
                T_e=r.fields["T_e"], tau=r.fields["Tau_LyEdge"],
                dist_cm=r.dist_cm)


# --------------------------------------------------------------------------
# reference ensembles, cached for the notebook
# --------------------------------------------------------------------------
RUNS = ["fcov03", "fcov1", "fcov3"]
F_COV = {"fcov03": 0.3, "fcov1": 1.0, "fcov3": 3.0}
SHELL = dict(rmin=0.5, rmax=4.0, rc=0.15)   # the inputs [pc]
ENSEMBLE_FILE = os.path.join(HERE, "reference_placements.npz")


def _ensemble_member(args):
    base, n, kind, seed, ndir = args
    gen = rsa_population if kind == "rsa" else independent_population
    xyz = gen(n, SHELL["rmin"], SHELL["rmax"], SHELL["rc"], seed)
    r = np.full(n, SHELL["rc"])
    return base, kind, seed, uncovered_fraction(xyz, r, ndir)[0], \
        sum_solid_angle(xyz, r)


def write_reference_ensembles(nseed=20, ndir=1_000_000, nproc=8):
    """Uncovered fraction and sum Omega_i/4pi of nseed RSA and nseed
    independent placements with the clump count of each run."""
    from multiprocessing import Pool
    jobs = []
    for b in RUNS:
        n = len(read_population(os.path.join(HERE, b + "_clumps.h5"))[1])
        for kind in ("rsa", "independent"):
            jobs += [(b, n, kind, 1000 + s, ndir) for s in range(nseed)]
    with Pool(nproc) as p:
        res = p.map(_ensemble_member, jobs)
    out = {}
    for b in RUNS:
        for kind in ("rsa", "independent"):
            sel = [x for x in res if x[0] == b and x[1] == kind]
            out[f"{b}_{kind}_funcov"] = np.array([x[3] for x in sel])
            out[f"{b}_{kind}_sumomega"] = np.array([x[4] for x in sel])
    np.savez(ENSEMBLE_FILE, **out)
    return out


# --------------------------------------------------------------------------
# tables and figure (used by the notebook and plot_clump_escape.py)
# --------------------------------------------------------------------------
def alpha_hg97(T):
    """Case-A and case-B H recombination coefficients [cm^3 s^-1], Hui &
    Gnedin (1997) fits as coded in src/recomb_mod.f90."""
    lam = 2.0 * 157807.0 / T
    a_A = 1.269e-13 * lam**1.503 / (1.0 + (lam / 0.522)**0.470)**1.923
    a_B = 2.753e-14 * lam**1.500 / (1.0 + (lam / 2.740)**0.407)**2.242
    return a_A, a_B


def skin_escape_estimate(absorbed_H, f_unc, T_skin=8.0e3, outward=0.5):
    """Order-of-magnitude escape of Lyman-continuum recombination photons
    from resolved ionized skins, which the single zone cannot form:
    the stellar photons absorbed by H, absorbed_H (fraction of the stellar
    emission), give alpha_1/alpha_A of their recombinations to n = 1 in a
    thin skin on the lit face; a share 'outward' of these leaves the skin
    into the cavity, and a share ~f_unc of those reaches infinity (the
    uncovered sky seen from near the center).  Assumes one generation
    (the photons sent into the neutral core are reprocessed there) and
    ignores dust in the skin."""
    a_A, a_B = alpha_hg97(T_skin)
    return absorbed_H * (a_A - a_B) / a_A * outward * f_unc


def measurement_table(ndir=2_000_000):
    """One row for each run: the code's escape fractions and the geometry."""
    ens = dict(np.load(ENSEMBLE_FILE)) if os.path.exists(ENSEMBLE_FILE) \
        else {}
    rows = []
    for b in RUNS + ["fcov1_dust"]:
        geo_base = "fcov1" if b == "fcov1_dust" else b
        xyz, r, keys = read_population(os.path.join(HERE, b + "_clumps.h5"))
        fu, mean_count, _ = uncovered_fraction(xyz, r, ndir)
        so = sum_solid_angle(xyz, r)
        e = escape_fractions(os.path.join(HERE, b + ".log"))
        s = run_summary(os.path.join(HERE, b + ".log"))
        st = clump_states(os.path.join(HERE, b + "_rates.h5"))
        row = dict(run=b, f_cov=F_COV[geo_base], N=len(r),
                   F_VOL=float(np.ravel(keys["F_VOL"])[0]),
                   F_AREA=float(np.ravel(keys["F_AREA"])[0]),
                   sum_omega=so, f_unc=fu, f_star=e["f_star"],
                   f_diffuse=e["f_diffuse"], f_total=e["f_total"],
                   exp_fcov=np.exp(-F_COV[geo_base]), exp_sumomega=np.exp(-so),
                   absorbed=e["absorbed"], Q=e["Q"],
                   tau_min=st["tau"].min(), xHII_max=st["x_HII"].max(),
                   n_Te_floor=int(np.count_nonzero(st["T_e"] <= 3000.0 * 1.0001)),
                   skin=skin_escape_estimate(e["absorbed"]["H0"], fu),
                   **packet_keywords(os.path.join(HERE, b + "_rates.h5")), **s)
        for kind in ("rsa", "independent"):
            k = f"{geo_base}_{kind}_funcov"
            if k in ens:
                row[kind + "_mean"] = ens[k].mean()
                row[kind + "_sd"] = ens[k].std(ddof=1)
                row[kind + "_n"] = len(ens[k])
        rows.append(row)
    return rows


def print_table(rows):
    print(f"{'run':11s} {'N':>5s} {'F_VOL':>6s} {'sumO':>6s} "
          f"{'f_star':>8s} {'f_unc':>8s} {'RSA ens':>15s} "
          f"{'indep ens':>15s} {'e^-sumO':>8s} {'e^-fcov':>8s} "
          f"{'f_dif':>8s} {'iter':>4s} {'wall':>5s} {'N_dif':>8s}")
    for w in rows:
        print(f"{w['run']:11s} {w['N']:5d} {w['F_VOL']:6.3f} "
              f"{w['sum_omega']:6.3f} {w['f_star']:8.5f} {w['f_unc']:8.5f} "
              f"{w.get('rsa_mean', np.nan):8.5f}+-{w.get('rsa_sd', np.nan):.4f} "
              f"{w.get('independent_mean', np.nan):8.5f}+-"
              f"{w.get('independent_sd', np.nan):.4f} "
              f"{w['exp_sumomega']:8.5f} {w['exp_fcov']:8.5f} "
              f"{w['f_diffuse']:8.1e} {w['iterations']:4d} {w['wall_s']:5.0f} "
              f"{w['diffuse_packets']:8d}")


def draw_figure(rows, out=None, ndir_map=300_000):
    """(a) escape fraction against f_cov: the code's stellar escape, the
    uncovered sky of the realized population, the RSA and independent
    ensembles and exp(-f_cov); (b) the number of clumps on each radial line
    of the f_cov = 1 population (Mollweide; white: uncovered)."""
    import matplotlib.pyplot as plt
    plt.rcParams.update({"text.usetex": True, "font.family": "serif",
                         "font.size": 10})
    fig = plt.figure(figsize=(7.4, 3.2), constrained_layout=True)
    ax = fig.add_subplot(1, 2, 1)
    base = [w for w in rows if w["run"] in RUNS]
    fc = np.array([w["f_cov"] for w in base])
    x = np.linspace(0.2, 3.3, 200)
    ax.plot(x, np.exp(-x), "k-", lw=0.8,
            label=r"$e^{-f_{\rm cov}}$ (independent clumps)")
    for kind, col, lab in (("independent", "0.55", "independent placement"),
                           ("rsa", "C0", "RSA placement")):
        if kind + "_mean" in base[0]:
            m = np.array([w[kind + "_mean"] for w in base])
            s = np.array([w[kind + "_sd"] for w in base])
            ax.errorbar(fc * (1.04 if kind == "rsa" else 0.96), m, yerr=s,
                        fmt="s", ms=3, color=col, capsize=2, lw=0.8,
                        label=lab + r" (20 seeds, mean $\pm$ sd)")
    ax.plot(fc, [w["f_unc"] for w in base], "o", mfc="none", mec="C3",
            ms=8, label="uncovered sky, realized population")
    ax.plot(fc, [w["f_star"] for w in base], "x", color="C3", ms=6,
            label=r"MoCHII $f_{\rm esc}$ (stellar photons)")
    dust = [w for w in rows if w["run"] == "fcov1_dust"]
    if dust:
        ax.plot([1.0], [dust[0]["f_star"]], "+", color="C2", ms=9,
                label=r"MoCHII $f_{\rm esc}$, with dust")
    ax.set_yscale("log")
    ax.set_xlabel(r"$f_{\rm cov}$ (requested mean number of clumps on a "
                  r"radial line)")
    ax.set_ylabel(r"escape fraction of the ionizing photons")
    ax.legend(fontsize=6.5, frameon=False, loc="lower left")
    ax.set_ylim(0.01, 1.0)

    ax2 = fig.add_subplot(1, 2, 2, projection="mollweide")
    xyz, r, _ = read_population(os.path.join(HERE, "fcov1_clumps.h5"))
    dirs = fibonacci_directions(ndir_map)
    cnt = covered_count(xyz, r, dirs)
    lon = np.arctan2(dirs[:, 1], dirs[:, 0])
    lat = np.arcsin(dirs[:, 2])
    cmap = plt.get_cmap("viridis", 4)
    sel = cnt > 0
    sc = ax2.scatter(lon[sel], lat[sel], c=np.minimum(cnt[sel], 4), s=0.15,
                     cmap=cmap, vmin=0.5, vmax=4.5, rasterized=True,
                     linewidths=0)
    ax2.set_xticklabels([])
    ax2.set_yticklabels([])
    ax2.grid(True, lw=0.3)
    ax2.set_title(r"$f_{\rm cov} = 1$: clumps on each radial line "
                  r"(white: none, " + f"{np.mean(cnt == 0):.3f}" +
                  r" of the sky)", fontsize=8)
    cb = fig.colorbar(sc, ax=ax2, orientation="horizontal", shrink=0.6,
                      ticks=[1, 2, 3, 4], pad=0.02)
    cb.ax.set_xticklabels(["1", "2", "3", r"$\ge 4$"])
    if out is not None:
        fig.savefig(out, dpi=200)
    return fig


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
LINE_RUNS = [("f_cov 0.3", "fcov03"), ("f_cov 1", "fcov1"), ("f_cov 3", "fcov3"), ("f_cov 1, dust", "fcov1_dust")]
# seen along +z
LINE_STYLE = dict(dyn=1.0e4, mask_frac=1.0e-3)   # image range, ratio mask
LINE_VIEW = dict(axis="z", npix=256, bounds=(-4.2, 4.2))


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
    """Writes clump_escape_line_images.png (line images) and clump_escape_line_ratio_maps.png
    (ratio maps) into out_dir when given; returns the two figures."""
    import line_maps
    o1 = o2 = None
    if out_dir is not None:
        o1 = os.path.join(out_dir, "clump_escape_line_images.png")
        o2 = os.path.join(out_dir, "clump_escape_line_ratio_maps.png")
    return (line_maps.draw_line_images(images, out=o1,
                                       dyn=LINE_STYLE["dyn"]),
            line_maps.draw_ratio_maps(images, out=o2,
                                      mask_frac=LINE_STYLE["mask_frac"]))


# --------------------------------------------------------------------------
# radial profiles about the star (tools/python/line_maps.py)
# --------------------------------------------------------------------------
PROFILE_RUNS = LINE_RUNS
PROFILE_EDGES = np.linspace(0.0, 4.0, 61)       # pc; the star at the origin


def radial_profile_set():
    """Projected (annuli, seen along +z) and 3D (shells) profiles of the
    four runs about the star."""
    from mochii_output import EmisData
    import line_maps
    return [(lab, line_maps.radial_profiles(
        EmisData(os.path.join(HERE, b + "_emis.h5")), PROFILE_EDGES))
        for lab, b in PROFILE_RUNS]


def draw_radial_profile_set(profiles, out_dir=None, scale=None, suffix="",
                            xlabel="[pc]", extra=None):
    """line_maps.draw_profile_files with the prefix clump_escape: writes
    clump_escape_projected_profiles{suffix}.png and
    clump_escape_radial_profiles{suffix}.png into out_dir when given."""
    import line_maps
    return line_maps.draw_profile_files(
        profiles, "clump_escape", out_dir, scale, suffix, xlabel, extra)


if __name__ == "__main__":
    write_reference_ensembles()
    print("wrote", ENSEMBLE_FILE)
