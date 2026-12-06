#!/usr/bin/env python3
"""Clumps lit by an isotropic external field: shading and ionization.

Functions shared by clump_external.ipynb and plot_clump_external.py.

Code output used (external_rates.h5, external.log): x_HII, x_HI, x_HeI,
x_HeII, T_e, n_e, n_H of every clump, and Ledger_H0 (absorption_ledger):
the photons absorbed by H0 in each clump [s^-1], row 0 the external field
(the source channel of the band packets), rows 1-8 the diffuse channels.

Transmission of the external field to a clump, from the realized
population.  An isotropic field of photon mean intensity J_N enters the
sphere r = rmax inward (ext_geometry = 'sph'); in vacuum a clump of radius
r receives pi J_N 4 pi r^2 photons/s.  Here a photon reaching clump i
through the other clumps is followed back: points p uniform on the surface
of clump i, arrival directions k cosine-weighted about the outward normal,
energies drawn from the photon spectrum of the field (4e4 K blackbody in
13.598-100 eV); the ray from p along k is traced to r = rmax through the
other clumps.
  T_geo(i): share of the rays that meet no other clump (opaque blockers);
  T(i):     mean of exp(-tau_block(E)) with the H0, He0 and He+ optical
            depth of the blockers in the code's final state;
  A_dir(i): estimated external-field H0 photoionizations of clump i,
            pi J_N 4 pi r^2 < exp(-tau_block) (1 - exp(-tau_i)) tau_H/tau_i >
            with tau_i along the chord 2 r (k.n) inside clump i.
A_dir is compared with Ledger_H0 row 0 of the code.
"""
import os
import re
import sys

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools", "python"))
E_HI, E_HEI, E_HEII = 13.598, 24.587, 54.416     # eV, src/define.f90
EION_MAX = 100.0
K_EV = 8.617333262e-5
EV = 1.602176634e-12


# --------------------------------------------------------------------------
# cross sections (as in src/photo_xsec.f90)
# --------------------------------------------------------------------------
def sigma_hydrogenic(E, Eth, Z):
    """Exact ground-state hydrogenic cross section [cm^2] (Osterbrock and
    Ferland 2006, Eq. 2.4)."""
    E = np.asarray(E, float)
    eps = np.sqrt(np.maximum(E / Eth - 1.0, 1e-300))
    s = 6.30e-18 / Z**2 * (Eth / E)**4 \
        * np.exp(4.0 - 4.0 * np.arctan(eps) / eps) \
        / (1.0 - np.exp(-2.0 * np.pi / eps))
    return np.where(E > Eth, s, 0.0)


def sigma_HeI(E):
    """He I: Verner et al. (1996) fit with the parameters of
    src/photo_xsec.f90 [cm^2]."""
    E = np.asarray(E, float)
    E0, s0, ya, P, yw, y0, y1 = 13.61, 949.2, 1.469, 3.188, 2.039, 0.4434, 2.136
    x = E / E0 - y0
    z = np.sqrt(x * x + y1 * y1)
    Q = 5.5 - 0.5 * P
    s = s0 * ((x - 1.0)**2 + yw**2) * z**(-Q) * (1.0 + np.sqrt(z / ya))**(-P)
    return np.where(E >= E_HEI, s * 1e-18, 0.0)


def field_photon_energies(rng, n, T=4.0e4):
    """Photon energies [eV] of a blackbody at T in [13.598, 100] eV, drawn
    from the photon-number spectrum E^2/(exp(E/kT) - 1)."""
    E = np.linspace(E_HI, EION_MAX, 20001)
    w = E**2 / np.expm1(E / (K_EV * T))
    c = np.cumsum(w)
    c /= c[-1]
    return np.interp(rng.random(n), c, E)


def mean_photon_energy(T=4.0e4):
    E = np.linspace(E_HI, EION_MAX, 20001)
    w = E**2 / np.expm1(E / (K_EV * T))
    return np.trapz(w * E, E) / np.trapz(w, E) * EV       # erg


# --------------------------------------------------------------------------
# code output
# --------------------------------------------------------------------------
def read_run(base="external"):
    path = os.path.join(HERE, base + "_rates.h5")
    with h5py.File(path, "r") as f:
        g = {k: f[k]["data"][()] for k in
             ("LeafXYZ", "LeafSize", "x_HII", "x_HI", "x_HeI", "x_HeII",
              "T_e", "n_e", "n_H", "Tau_LyEdge", "Ledger_H0")}
        a = f["Gamma_HI"].attrs
        g["dist_cm"] = float(np.ravel(a["DIST_CM"])[0])
        g["rmax"] = float(np.ravel(a["SPHERE_R"])[0])
        g["converged"] = bool(np.ravel(a["CONVERGD"])[0])
        g["iterations"] = int(np.ravel(a["NITERDON"])[0])
        g["F_VOL"] = float(np.ravel(a["F_VOL"])[0])
        g["F_AREA"] = float(np.ravel(a["F_AREA"])[0])
    g["r"] = 0.5 * g["LeafSize"]
    g["d"] = np.sqrt((g["LeafXYZ"]**2).sum(axis=0))
    g["V_cm3"] = 4.0 / 3.0 * np.pi * (g["r"] * g["dist_cm"])**3
    return g


def read_input_value(key, base="external"):
    txt = open(os.path.join(HERE, base + ".in")).read()
    return float(re.search(r"par%" + key + r"\s*=\s*([-0-9.eE+]+)", txt)
                 .group(1))


def wall_time(base="external"):
    with open(os.path.join(HERE, base + ".log")) as f:
        for line in f:
            if line.startswith("WALL"):
                return float(line.split()[1])
    return None


# --------------------------------------------------------------------------
# transmission and direct absorption from the realized population
# --------------------------------------------------------------------------
def _clump_rays(args):
    i, run, nray, seed = args
    rng = np.random.default_rng(seed + i)
    c = run["LeafXYZ"].T                       # (N, 3) code length
    r = run["r"]
    dcm = run["dist_cm"]
    # surface points and cosine-weighted outward directions
    n = rng.normal(size=(nray, 3))
    n /= np.linalg.norm(n, axis=1)[:, None]
    p = c[i] + r[i] * n
    u1, u2 = rng.random(nray), rng.random(nray)
    ct = np.sqrt(u1)                           # cos about the normal
    st = np.sqrt(1.0 - ct * ct)
    ph = 2.0 * np.pi * u2
    a = np.where(np.abs(n[:, :1]) < 0.9, [[1.0, 0, 0]], [[0, 1.0, 0]])
    e1 = np.cross(n, a)
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(n, e1)
    k = ct[:, None] * n + (st * np.cos(ph))[:, None] * e1 \
        + (st * np.sin(ph))[:, None] * e2
    E = field_photon_energies(rng, nray)
    sH, sHe1, sHe2 = sigma_hydrogenic(E, E_HI, 1), sigma_HeI(E), \
        sigma_hydrogenic(E, E_HEII, 2)
    yHe = 0.1
    # optical depth per unit length [1/code length] of every clump at E
    nH = run["n_H"]
    kap_H = (nH * run["x_HI"])[None, :] * sH[:, None]
    kap = kap_H + (nH * yHe * run["x_HeI"])[None, :] * sHe1[:, None] \
        + (nH * yHe * run["x_HeII"])[None, :] * sHe2[:, None]
    # chords of the rays through the other clumps
    q = c[None, :, :] - p[:, None, :]          # (nray, N, 3)
    b = np.einsum("mnk,mk->mn", q, k)          # projection on the ray
    d2 = np.einsum("mnk,mnk->mn", q, q) - b * b
    h2 = r[None, :]**2 - d2
    hit = (h2 > 0) & (b > 0)
    hit[:, i] = False
    h = np.sqrt(np.where(hit, h2, 0.0))
    # segment of the chord in front of p (p lies outside every other clump)
    chord = np.where(hit, 2.0 * h, 0.0)
    tau_block = (chord * kap).sum(axis=1) * dcm
    blocked = hit.any(axis=1)
    tau_self = kap[:, i] * 2.0 * r[i] * ct * dcm
    fH = kap_H[:, i] / np.maximum(kap[:, i], 1e-300)
    trans = np.exp(-tau_block)
    absorbed = trans * (-np.expm1(-tau_self)) * fH
    return 1.0 - blocked.mean(), trans.mean(), absorbed.mean(), \
        (-np.expm1(-tau_self) * fH).mean()


def transmission_table(run, nray=1500, seed=11, nproc=8):
    """T_geo, T, the absorbed share of the arriving photons, and the
    absorbed share in vacuum, for every clump."""
    from multiprocessing import Pool
    slim = {k: run[k] for k in ("LeafXYZ", "r", "dist_cm", "n_H", "x_HI",
                                "x_HeI", "x_HeII")}
    jobs = [(i, slim, nray, seed) for i in range(len(run["r"]))]
    with Pool(nproc) as pool:
        res = np.array(pool.map(_clump_rays, jobs, chunksize=8))
    return dict(T_geo=res[:, 0], T=res[:, 1], absorbed_share=res[:, 2],
                absorbed_share_vacuum=res[:, 3])


def direct_absorption(run, tt, J=None):
    """Estimated external-field H0 photoionizations of every clump."""
    if J is None:
        J = read_input_value("ext_intensity")
    JN = J / mean_photon_energy()
    area = 4.0 * np.pi * (run["r"] * run["dist_cm"])**2
    return np.pi * JN * area * tt["absorbed_share"], np.pi * JN * area


# --------------------------------------------------------------------------
# photoionization balance of one opaque uniform zone
# --------------------------------------------------------------------------
def alpha_B_hg97(T):
    """Case-B H recombination coefficient, Hui and Gnedin (1997) fit as coded
    in src/recomb_mod.f90 [cm^3 s^-1]."""
    lam = 2.0 * 157807.0 / T
    return 2.753e-14 * lam**1.500 / (1.0 + (lam / 2.740)**0.407)**2.242


def balance_x(supply, nH, V, T, ne_other=0.0):
    """x_HII of a zone that absorbs every photon it receives, with the
    diffuse photons absorbed on the spot (case B):
    alpha_B (x nH + ne_other) x nH V = supply; capped at 1."""
    a = alpha_B_hg97(T) * nH * nH * V
    b = alpha_B_hg97(T) * ne_other * nH * V
    x = (-b + np.sqrt(b * b + 4 * a * supply)) / (2 * a)
    return np.minimum(x, 1.0)


# --------------------------------------------------------------------------
# summary and figure (used by the notebook and plot_clump_external.py)
# --------------------------------------------------------------------------
TABLE_FILE = os.path.join(HERE, "transmission_table.npz")


def load_or_compute_transmission(run, nray=1500):
    """The transmission table of the realized population (cached in
    transmission_table.npz; computed when absent)."""
    if os.path.exists(TABLE_FILE):
        return dict(np.load(TABLE_FILE))
    tt = transmission_table(run, nray=nray)
    np.savez(TABLE_FILE, **tt)
    return tt


def alpha_A_hg97(T):
    lam = 2.0 * 157807.0 / T
    return 1.269e-13 * lam**1.503 / (1.0 + (lam / 0.522)**0.470)**1.923


def summary(run, tt):
    """Numbers quoted in the README and the notebook."""
    A, S = direct_absorption(run, tt)
    L0 = run["Ledger_H0"][0]
    Ldif = run["Ledger_H0"][1:9].sum(axis=0)
    x, nH, V, T = run["x_HII"], run["n_H"], run["V_cm3"], run["T_e"]
    ne_o = run["n_e"] - x * nH
    xB = balance_x(A, nH, V, T, ne_o)
    rec_A = alpha_A_hg97(T) * run["n_e"] * x * nH * V
    out = dict(N=len(x), F_VOL=run["F_VOL"], F_AREA=run["F_AREA"],
               iterations=run["iterations"], converged=run["converged"],
               wall_s=wall_time(), S_vacuum=S[0],
               capacity_8000K=alpha_B_hg97(8.0e3) * 1.1e4 * V[0],
               A_ratio_total=A.sum() / L0.sum(),
               A_ratio_pct=np.percentile(A / L0, [5, 50, 95]),
               xB_ratio_pct=np.percentile(xB / x, [5, 50, 95]),
               ion_over_rec_pct=np.percentile((L0 + Ldif) / rec_A,
                                              [5, 50, 95]),
               diffuse_over_direct=Ldif.sum() / L0.sum(),
               dif1_over_direct=np.median(run["Ledger_H0"][1] / L0),
               T_range=(tt["T"].min(), tt["T"].max()),
               T_geo_minus_T_max=np.max(np.abs(tt["T_geo"] - tt["T"])),
               x_range=(x.min(), x.max()),
               Te_pct=np.percentile(T, [5, 50, 95]),
               corr_T_x=np.corrcoef(tt["T"], x)[0, 1],
               corr_d_x=np.corrcoef(run["d"], x)[0, 1],
               absorbed_vacuum_median=np.median(tt["absorbed_share_vacuum"]),
               A=A, xB=xB,
               **packet_keywords(os.path.join(HERE, "external_rates.h5")))
    return out


def print_summary(s):
    print(f"N = {s['N']}, F_VOL = {s['F_VOL']:.4f}, F_AREA = {s['F_AREA']:.4f}; "
          f"converged = {s['converged']} after {s['iterations']} iterations, "
          f"wall {s['wall_s']:.0f} s; nphotons {s['nphotons']:.0f}, diffuse "
          f"packets {s['diffuse_packets']}, QMCSEED {s['QMCSEED']}")
    print(f"photons reaching an unshaded clump: {s['S_vacuum']:.4e} /s; "
          f"its case-B capacity at 8000 K (n_e = 1.1 n_H): "
          f"{s['capacity_8000K']:.4e} /s")
    print(f"transmission T: {s['T_range'][0]:.3f} - {s['T_range'][1]:.3f}; "
          f"max |T_geo - T| = {s['T_geo_minus_T_max']:.1e}")
    print(f"x_HII: {s['x_range'][0]:.3f} - {s['x_range'][1]:.3f}; T_e 5/50/95%: "
          + " ".join(f"{v:.0f}" for v in s["Te_pct"]) + " K")
    print(f"correlation of x_HII with T: {s['corr_T_x']:.3f}, with d: "
          f"{s['corr_d_x']:.3f}")
    print(f"external-field H0 photoionizations, estimate/MoCHII: total "
          f"{s['A_ratio_total']:.4f}, clumps 5/50/95%: "
          + " ".join(f"{v:.3f}" for v in s["A_ratio_pct"]))
    print(f"diffuse/direct H0 photoionizations (MoCHII): "
          f"{s['diffuse_over_direct']:.3f}; channel dif1 (H continuum, own and "
          f"neighbors) / direct (median): {s['dif1_over_direct']:.3f}")
    print(f"x_HII from the case-B balance with the estimated direct supply / "
          f"MoCHII, 5/50/95%: " + " ".join(f"{v:.3f}" for v in s["xB_ratio_pct"]))
    print(f"(all H0 photoionizations)/(alpha_A n_e n_p V, HG97 fit), "
          f"5/50/95%: " + " ".join(f"{v:.4f}" for v in s["ion_over_rec_pct"]))


def draw_figure(run, tt, s, out=None):
    """(a) x_HII against the distance of the clump center, colored by T;
    (b) x_HII against T with the case-B balance of an opaque zone;
    (c) external-field H0 photoionizations, estimate over MoCHII."""
    import matplotlib.pyplot as plt
    plt.rcParams.update({"text.usetex": True, "font.family": "serif",
                         "font.size": 9})
    fig, axs = plt.subplots(1, 3, figsize=(7.6, 2.7), constrained_layout=True)
    x, T = run["x_HII"], tt["T"]
    sc = axs[0].scatter(run["d"], x, c=T, s=5, cmap="viridis",
                        edgecolors="none")
    axs[0].set_xlabel(r"distance of the clump center [pc]")
    axs[0].set_ylabel(r"$x_{\rm HII}$ of the clump")
    cb = fig.colorbar(sc, ax=axs[0], pad=0.01)
    cb.set_label(r"transmission $T$", fontsize=8)

    axs[1].scatter(T, x, s=4, color="C0", edgecolors="none",
                   label=r"MoCHII")
    axs[1].scatter(T, s["xB"], s=2, color="C3", edgecolors="none",
                   label=r"balance, estimated supply")
    tg = np.linspace(0.0, 1.0, 200)
    med = np.median
    curve = balance_x(s["S_vacuum"] * tg * s["absorbed_vacuum_median"],
                      run["n_H"][0], run["V_cm3"][0], med(run["T_e"]),
                      med(run["n_e"] - x * run["n_H"]))
    axs[1].plot(tg, curve, "k-", lw=0.8,
                label=r"balance, median $T_e$")
    axs[1].set_xlabel(r"transmission $T$ of the external field")
    axs[1].set_ylabel(r"$x_{\rm HII}$")
    axs[1].set_xlim(0, 1)
    axs[1].set_ylim(0, 1)
    axs[1].legend(fontsize=6, frameon=False, loc="lower right")

    L0 = run["Ledger_H0"][0]
    axs[2].plot(T, s["A"] / L0, ".", ms=2)
    axs[2].axhline(1.0, color="k", lw=0.6)
    axs[2].set_xlabel(r"transmission $T$")
    axs[2].set_ylabel(r"external-field H$^0$ photoionizations:" "\n"
                      r"estimate / MoCHII ledger", fontsize=8)
    axs[2].set_xlim(0, 0.7)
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
LINE_RUNS = [("external", "external")]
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
    """Writes clump_external_line_images.png (line images) and clump_external_line_ratio_maps.png
    (ratio maps) into out_dir when given; returns the two figures."""
    import line_maps
    o1 = o2 = None
    if out_dir is not None:
        o1 = os.path.join(out_dir, "clump_external_line_images.png")
        o2 = os.path.join(out_dir, "clump_external_line_ratio_maps.png")
    return (line_maps.draw_line_images(images, out=o1,
                                       dyn=LINE_STYLE["dyn"]),
            line_maps.draw_ratio_maps(images, out=o2,
                                      mask_frac=LINE_STYLE["mask_frac"]))


# --------------------------------------------------------------------------
# radial profiles about the center (tools/python/line_maps.py)
# --------------------------------------------------------------------------
PROFILE_EDGES = np.linspace(0.0, 4.0, 61)       # pc; the center of the sphere


def radial_profile_set():
    """Projected (annuli, seen along +z) and 3D (shells) profiles about the
    center, with the transmission T of the field to each clump
    (transmission_table) averaged over the shells like the state."""
    from mochii_output import EmisData
    import line_maps
    e = EmisData(os.path.join(HERE, "external_emis.h5"))
    run = read_run()
    if not np.array_equal(run["LeafXYZ"], e.xyz):
        raise ValueError("external_rates.h5 and external_emis.h5 list the "
                         "clumps in different orders")
    tt = load_or_compute_transmission(run)
    return [("external", line_maps.radial_profiles(
        e, PROFILE_EDGES, extra={"T": tt["T"]}))]


def draw_radial_profile_set(profiles, out_dir=None, scale=None, suffix="",
                            xlabel="[pc]", extra=None):
    """line_maps.draw_profile_files with the prefix clump_external: writes
    clump_external_projected_profiles{suffix}.png and
    clump_external_radial_profiles{suffix}.png into out_dir when given."""
    import line_maps
    return line_maps.draw_profile_files(
        profiles, "clump_external", out_dir, scale, suffix, xlabel, extra)
