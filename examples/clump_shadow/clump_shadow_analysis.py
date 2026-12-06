#!/usr/bin/env python3
"""A clump in the shadow of another: code output and an independent estimate.

Functions shared by clump_shadow.ipynb and plot_clump_shadow.py.

Code side: the rates files <base>_rates.h5 of the two runs (x_HII, T_e,
n_e, n_H, Tau_LyEdge of the three clumps F, S, C in the table order) and
the dataset Ledger_H0 (absorption_ledger = .true.): the photons absorbed by
H0 in each clump [s^-1], by source channel (row 0 the star, rows 1-8 the
diffuse channels 'dif1 HI' (H recombination continuum), 'dif2 HeI' (He I
recombination continuum), 'dif3 HeII', 'dif4 HeI' (He I two-photon and
line photons that ionize H), 'dif5 HeII', 'dif6 met', 'dif7 ff',
'dif8 val'; ion_score_mod.f90, ion_score_report_ledger).

Estimate of the H-ionizing recombination photons that reach S.
Assumptions:
  (a) Each emitter is a uniform sphere: the H Lyman-continuum emission is
      alpha_1(T_e) n_e n_p V, spread uniformly over the clump volume, with
      the photon spectrum n(E) dE ~ E^2 sigma_HI(E) exp[-(E - E_th)/kT_e] dE
      (Milne relation; sigma_HI the exact ground-state hydrogenic cross
      section, Osterbrock & Ferland 2006 Eq. 2.4, as in src/photo_xsec.f90).
      T_e, n_e, x_HII, x_HI are the code's values of that clump.
  (b) Inside the emitter the photon is attenuated by H0 alone,
      tau = n_H x_HI sigma_HI(E) L (helium does not absorb below 24.6 eV,
      where nearly all of these photons lie); between clumps is vacuum.
  (c) S absorbs every photon that enters it (its Tau_LyEdge is ~ 900).
  (d) Only the H recombination continuum (channel dif1) is estimated; the
      helium channels are taken from the code's ledger and listed apart.
  (e) The ionization balance of S counts its own Lyman-continuum photons
      that it reabsorbs: alpha_A n_e n_p V = N_ext + alpha_1 n_e n_p V
      (1 - P_S), with P_S its own mean escape probability.
"""
import os
import sys

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools", "python"))

NAMES = ["F", "S", "C"]          # table order (make_clump_table.py)
E_TH = 13.598                    # eV, eth_HI of src/define.f90
SIGMA0 = 6.30e-18                # cm^2, threshold hydrogenic value
K_EV = 8.617333262e-5            # eV/K
ME = 9.1093837015e-28            # g
C_CM = 2.99792458e10             # cm/s
EV = 1.602176634e-12             # erg
H_PLANCK = 6.62607015e-27        # erg s
KB = 1.380649e-16                # erg/K
CHANNELS = ["star", "dif1 HI", "dif2 HeI", "dif3 HeII", "dif4 HeI",
            "dif5 HeII", "dif6 met", "dif7 ff", "dif8 val", "star FUV"]


# --------------------------------------------------------------------------
# code output
# --------------------------------------------------------------------------
def read_run(base):
    """Clump arrays of one run and the ledger (channel, clump) [s^-1]."""
    path = os.path.join(HERE, base + "_rates.h5")
    with h5py.File(path, "r") as f:
        g = {k: f[k]["data"][()] for k in
             ("LeafXYZ", "LeafSize", "x_HII", "x_HI", "T_e", "n_e", "n_H",
              "Tau_LyEdge", "Gamma_HI", "x_HeII", "Ledger_H0")}
        dist_cm = float(np.ravel(f["Gamma_HI"].attrs["DIST_CM"])[0])
        conv = int(np.ravel(f["Gamma_HI"].attrs["CONVERGD"])[0])
        niter = int(np.ravel(f["Gamma_HI"].attrs["NITERDON"])[0])
    g["r_cm"] = 0.5 * g["LeafSize"] * dist_cm
    g["xyz_cm"] = g["LeafXYZ"] * dist_cm
    g["V"] = 4.0 / 3.0 * np.pi * g["r_cm"]**3
    g["dist_cm"] = dist_cm
    g["converged"], g["iterations"] = conv, niter
    return g


def wall_time(base):
    """Wall time [s] from the WALL line run.sh appends to the log."""
    with open(os.path.join(HERE, base + ".log")) as f:
        for line in f:
            if line.startswith("WALL"):
                return float(line.split()[1])
    return None


# --------------------------------------------------------------------------
# atomic physics of the estimate
# --------------------------------------------------------------------------
def sigma_HI(E):
    """Exact ground-state hydrogenic cross section [cm^2], E in eV."""
    E = np.asarray(E, dtype=float)
    eps = np.sqrt(np.maximum(E / E_TH - 1.0, 1e-300))
    s = SIGMA0 * (E_TH / E)**4 * np.exp(4.0 - 4.0 * np.arctan(eps) / eps) \
        / (1.0 - np.exp(-2.0 * np.pi / eps))
    return np.where(E > E_TH, s, np.where(E == E_TH, SIGMA0, 0.0))


def recombination_grid(T, n=4000, span=40.0):
    """Energies [eV] above E_TH and the normalized photon spectrum n(E)
    of recombinations to n = 1 at T [K] (Milne relation)."""
    kT = K_EV * T
    E = E_TH + kT * np.linspace(1e-6, span, n)
    w = E**2 * sigma_HI(E) * np.exp(-(E - E_TH) / kT)
    w /= np.trapz(w, E)
    return E, w


def alpha_1(T):
    """Recombination coefficient to the H ground state [cm^3 s^-1] from the
    Milne relation with the exact cross section:
    alpha_1 = int v sigma_rec(v) f(v) dv, f the Maxwellian, and
    sigma_rec = (g_1/g_+) (h nu)^2 / (m c v)^2 sigma_HI(nu), g_1/g_+ = 2,
    h nu = E_th + m v^2/2."""
    kT = KB * T
    E = E_TH + K_EV * T * np.linspace(1e-6, 60.0, 20000)    # eV
    hnu = E * EV
    v = np.sqrt(2.0 * (hnu - E_TH * EV) / ME)
    srec = 2.0 * hnu**2 / (ME * C_CM * v)**2 * sigma_HI(E)
    fv = 4.0 * np.pi * v**2 * (ME / (2 * np.pi * kT))**1.5 \
        * np.exp(-ME * v**2 / (2 * kT))
    dv_dE = EV / (ME * v)
    return np.trapz(v * srec * fv * dv_dE, E)


def alpha_B_hg97(T):
    """Case-B H recombination coefficient, Hui & Gnedin (1997) fit as coded
    in src/recomb_mod.f90 (recomb_model = 'hui_gnedin')."""
    lam = 2.0 * 157807.0 / T
    return 2.753e-14 * lam**1.500 / (1.0 + (lam / 2.740)**0.407)**2.242


def escape_probability_sphere(tau_r):
    """Mean escape probability of photons emitted uniformly in a uniform
    sphere of radial optical depth tau_r (no scattering)."""
    t = np.asarray(tau_r, dtype=float)
    small = t < 1e-4
    ts = np.where(small, 1.0, t)
    p = 3.0 / (4.0 * ts) * (1.0 - 1.0 / (2.0 * ts**2)
                            + (1.0 / ts + 1.0 / (2.0 * ts**2))
                            * np.exp(-2.0 * ts))
    return np.where(small, 1.0 - 0.75 * t, p)


def mean_escape(T, nHI, r_cm):
    """Escape probability averaged over the recombination spectrum."""
    E, w = recombination_grid(T)
    return np.trapz(w * escape_probability_sphere(nHI * sigma_HI(E) * r_cm),
                    E)


# --------------------------------------------------------------------------
# transfer from an emitting clump to S
# --------------------------------------------------------------------------
def solid_angle_fraction(D, r):
    """Omega/4pi of a sphere of radius r whose center is at distance D."""
    return 0.5 * (1.0 - np.sqrt(1.0 - (r / D)**2))


def chord_exit(p, u, c, r):
    """Path length from points p (n,3) along unit u (n,3) to the surface of
    the sphere (c, r) that contains them."""
    q = p - c
    b = np.einsum("ij,ij->i", q, u)
    cc = np.einsum("ij,ij->i", q, q) - r * r
    return -b + np.sqrt(np.maximum(b * b - cc, 0.0))


def transfer_to_target(run, i_em, i_tg, n=400_000, seed=7):
    """Fraction of the Lyman-continuum photons emitted in clump i_em that
    leave it and enter clump i_tg (Monte Carlo over emission points, the
    recombination spectrum and the directions inside the cone of i_tg).

    Returns (fraction, point-source estimate P_esc * Omega/4pi)."""
    rng = np.random.default_rng(seed)
    c_e, r_e = run["xyz_cm"][:, i_em], run["r_cm"][i_em]
    c_t, r_t = run["xyz_cm"][:, i_tg], run["r_cm"][i_tg]
    nHI = run["n_H"][i_em] * run["x_HI"][i_em]
    T = run["T_e"][i_em]
    # uniform points in the emitter
    u = rng.normal(size=(n, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    p = c_e + u * (r_e * rng.random(n)**(1.0 / 3.0))[:, None]
    # direction uniform in the cone of the target seen from p
    axis = c_t - p
    dist = np.linalg.norm(axis, axis=1)
    axis /= dist[:, None]
    cos_max = np.sqrt(1.0 - (r_t / dist)**2)
    omega = 0.5 * (1.0 - cos_max)            # Omega/4pi from p
    mu = 1.0 - rng.random(n) * (1.0 - cos_max)
    phi = 2.0 * np.pi * rng.random(n)
    a = np.where(np.abs(axis[:, :1]) < 0.9, [[1.0, 0, 0]], [[0, 1.0, 0]])
    e1 = np.cross(axis, a)
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(axis, e1)
    s = np.sqrt(1.0 - mu * mu)
    d = mu[:, None] * axis + (s * np.cos(phi))[:, None] * e1 \
        + (s * np.sin(phi))[:, None] * e2
    L = chord_exit(p, d, c_e, r_e)
    # photon energies from the recombination spectrum
    E, w = recombination_grid(T)
    cdf = np.cumsum(w)
    cdf /= cdf[-1]
    En = np.interp(rng.random(n), cdf, E)
    frac = np.mean(omega * np.exp(-nHI * sigma_HI(En) * L))
    D = np.linalg.norm(c_t - c_e)
    point = mean_escape(T, nHI, r_e) * solid_angle_fraction(D, r_t)
    return frac, point


def lyc_emission(run, i):
    """alpha_1(T_e) n_e n_p V of clump i [s^-1]."""
    return alpha_1(run["T_e"][i]) * run["n_e"][i] \
        * run["n_H"][i] * run["x_HII"][i] * run["V"][i]


def shadow_estimate(run):
    """Estimated H0 absorption of S by the H recombination continuum and
    the x_HII of S that balances it (assumptions (a)-(e) above)."""
    iS = NAMES.index("S")
    out = {}
    ext = 0.0
    for name in ("F", "C"):
        i = NAMES.index(name)
        N = lyc_emission(run, i)
        frac, point = transfer_to_target(run, i, iS)
        out[name] = dict(N_lyc=N, P_esc=mean_escape(
            run["T_e"][i], run["n_H"][i] * run["x_HI"][i], run["r_cm"][i]),
            frac=frac, point=point, to_S=N * frac)
        ext += N * frac
    T_S = run["T_e"][iS]
    P_S = mean_escape(T_S, run["n_H"][iS] * run["x_HI"][iS], run["r_cm"][iS])
    self_abs = lyc_emission(run, iS) * (1.0 - P_S)
    out["S_self"] = dict(N_lyc=lyc_emission(run, iS), P_esc=P_S,
                         absorbed=self_abs)
    out["external"] = ext
    out["dif1_predicted"] = ext + self_abs
    out["dif1_code"] = run["Ledger_H0"][1, iS]
    out["helium_code"] = run["Ledger_H0"][2:9, iS].sum()
    # balance of S: [alpha_B + alpha_1 P_S] n_e n_p V = N_ext (+ helium)
    a1 = alpha_1(T_S)
    a_eff = alpha_B_hg97(T_S) + a1 * P_S
    nH, V = run["n_H"][iS], run["V"][iS]
    ne_other = run["n_e"][iS] - run["x_HII"][iS] * nH   # He, metals
    for key, N in (("x_HII_H_only", ext),
                   ("x_HII_with_helium", ext + out["helium_code"])):
        # a_eff (x nH + ne_other) x nH V = N
        A, B, C = a_eff * nH * nH * V, a_eff * ne_other * nH * V, -N
        out[key] = (-B + np.sqrt(B * B - 4 * A * C)) / (2 * A)
    out["x_HII_code"] = run["x_HII"][iS]
    out["alpha_1_S"], out["alpha_B_S"] = a1, alpha_B_hg97(T_S)
    return out


# --------------------------------------------------------------------------
# table and figure (used by the notebook and plot_clump_shadow.py)
# --------------------------------------------------------------------------
RUNS = ["transported", "on_the_spot"]


def print_table(runs):
    """State of the three clumps in both runs."""
    for b in RUNS:
        k = packet_keywords(os.path.join(HERE, b + "_rates.h5"))
        print(f"{b}: converged={bool(runs[b]['converged'])} after "
              f"{runs[b]['iterations']} iterations, wall {wall_time(b):.0f} s, "
              f"nphotons {k['nphotons']:.0f}, diffuse packets {k['diffuse_packets']}, "
              f"QMCSEED {k['QMCSEED']}")
    print(f"{'run':12s} {'clump':5s} {'x_HII':>10s} {'T_e [K]':>8s} "
          f"{'n_e':>8s} {'Tau_LyEdge':>10s} {'Gamma_HI [1/s]':>14s} "
          f"{'H0 abs: star':>13s} {'diffuse':>10s}")
    for b in RUNS:
        r = runs[b]
        for i, nm in enumerate(NAMES):
            print(f"{b:12s} {nm:5s} {r['x_HII'][i]:10.3e} {r['T_e'][i]:8.0f} "
                  f"{r['n_e'][i]:8.3g} {r['Tau_LyEdge'][i]:10.3g} "
                  f"{r['Gamma_HI'][i]:14.3e} {r['Ledger_H0'][0, i]:13.3e} "
                  f"{r['Ledger_H0'][1:9, i].sum():10.3e}")


def print_estimate(est):
    print("H Lyman-continuum photons reaching S [1/s] (estimate):")
    for nm in ("F", "C"):
        e = est[nm]
        print(f"  from {nm}: emitted {e['N_lyc']:.4e}, mean escape "
              f"{e['P_esc']:.4g}, fraction into S {e['frac']:.4e} "
              f"(point source {e['point']:.4e}) -> {e['to_S']:.4e}")
    s = est["S_self"]
    print(f"  S itself: emitted {s['N_lyc']:.4e}, escape {s['P_esc']:.4g}, "
          f"reabsorbed {s['absorbed']:.4e}")
    print(f"  H0 absorption of S by channel dif1: estimate "
          f"{est['dif1_predicted']:.4e}, MoCHII ledger {est['dif1_code']:.4e}"
          f" (ratio {est['dif1_code'] / est['dif1_predicted']:.3f})")
    print(f"  helium channels (MoCHII ledger, not estimated): "
          f"{est['helium_code']:.4e}")
    print(f"  x_HII of S: estimate {est['x_HII_H_only']:.4f} (H channel only), "
          f"{est['x_HII_with_helium']:.4f} (with the helium channels of the "
          f"ledger); MoCHII {est['x_HII_code']:.4f}")


def draw_figure(runs, est, out=None):
    """(a) the layout; (b) x_HII of each clump in both runs; (c) H0
    absorption in S by channel, MoCHII against the estimate."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, Polygon
    plt.rcParams.update({"text.usetex": True, "font.family": "serif",
                         "font.size": 10})
    fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.8),
                            constrained_layout=True,
                            gridspec_kw=dict(width_ratios=[1.0, 1.0, 1.1]))
    r = runs["transported"]
    ax = axs[0]
    xyz, rc = r["LeafXYZ"], 0.5 * r["LeafSize"]
    half = np.arcsin(rc[0] / np.linalg.norm(xyz[:, 0]))
    L = 2.6
    ax.add_patch(Polygon([[0, 0], [L * np.tan(half), L], [-L * np.tan(half), L]],
                         closed=True, fc="0.88", ec="none"))
    cols = {"F": "0.25", "S": "C0", "C": "C3"}
    for i, nm in enumerate(NAMES):
        ax.add_patch(Circle((xyz[0, i], xyz[2, i]), rc[i], fc=cols[nm],
                            ec="k", lw=0.5, alpha=0.85))
        ax.text(xyz[0, i] + rc[i] + 0.06, xyz[2, i], nm, va="center")
    ax.plot([0], [0], marker="*", ms=10, color="C1")
    ax.set_xlim(-0.8, 1.6)
    ax.set_ylim(-0.2, 2.6)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$x$ [pc]")
    ax.set_ylabel(r"$z$ [pc]")
    ax.set_title("layout (gray: shadow of F)", fontsize=9)

    ax = axs[1]
    floor = 1e-6
    for k, (b, mk) in enumerate((("transported", "o"), ("on_the_spot", "s"))):
        x = runs[b]["x_HII"]
        ax.plot(np.arange(3) + (k - 0.5) * 0.15, np.maximum(x, floor), mk,
                mfc="none" if k else None, color="C0" if k == 0 else "C3",
                label=b.replace("_", r"\_"))
    ax.plot([1], [est["x_HII_with_helium"]], "_", ms=16, color="k",
            label="estimate (S)")
    ax.annotate(r"$4\times10^{-22}$", (1.08, floor), fontsize=7,
                xytext=(1.15, 4 * floor))
    ax.set_yscale("log")
    ax.set_ylim(floor / 2, 2)
    ax.set_xticks(range(3))
    ax.set_xticklabels(NAMES)
    ax.set_ylabel(r"$x_{\rm HII}$ of the clump")
    ax.legend(fontsize=7, frameon=False, loc="center left")

    ax = axs[2]
    led = r["Ledger_H0"][:, NAMES.index("S")]
    labels = [r"dif1 H\,\textsc{i}", r"dif2 He\,\textsc{i}",
              r"dif4 He\,\textsc{i}", "other"]
    code = np.array([led[1], led[2], led[4], led[3] + led[5:9].sum()]) / 1e43
    y = np.arange(len(labels))
    ax.barh(y, code, color="C0", height=0.55, label="MoCHII ledger")
    ext_C = est["C"]["to_S"] / 1e43
    self_S = est["S_self"]["absorbed"] / 1e43
    ax.barh([0.0], [ext_C], left=[0.0], height=0.2, color="C3",
            label="estimate: from C")
    ax.barh([0.0], [self_S], left=[ext_C], height=0.2, color="C1",
            label="estimate: S itself")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel(r"H$^0$ photoionizations in S [$10^{43}$ s$^{-1}$]")
    ax.legend(fontsize=7, frameon=False, loc="lower right")
    ax.set_title(r"transported: what ionizes S", fontsize=9)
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
LINE_RUNS = [("transported", "transported"), ("on_the_spot", "on_the_spot")]
# seen along +y: image plane (x, z), F, S on the z axis, C at x = 1
LINE_STYLE = dict(dyn=1.0e5, mask_frac=1.0e-5)   # S is 3e-4 of the peak in H alpha
LINE_VIEW = dict(axis="y", npix=256, bounds=(-0.5, 2.5))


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
    """Writes clump_shadow_line_images.png (line images) and clump_shadow_line_ratio_maps.png
    (ratio maps) into out_dir when given; returns the two figures."""
    import line_maps
    o1 = o2 = None
    if out_dir is not None:
        o1 = os.path.join(out_dir, "clump_shadow_line_images.png")
        o2 = os.path.join(out_dir, "clump_shadow_line_ratio_maps.png")
    return (line_maps.draw_line_images(images, out=o1,
                                       dyn=LINE_STYLE["dyn"]),
            line_maps.draw_ratio_maps(images, out=o2,
                                      mask_frac=LINE_STYLE["mask_frac"]))
