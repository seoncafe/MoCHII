#!/usr/bin/env python3
"""Measurements of examples/clump_single_zone, shared by the notebook.

clump_single_zone.ipynb imports these functions and shows the tables and the
figures; run as a script, this file prints the same tables and writes the
same figures (PNG) without Jupyter:

    python3 sz_analysis.py

For each density n_H the run zone_n<n>.h5 treats the clump as one uniform
zone (grid_type = 'clump', one row of clump_n<n>.h5) and car_n<n>.h5
resolves the same gas on a 112^3 grid.  Compared:

  x_HII, x_HeII   the zone value against the volume average over the gas
                  cells of the resolved run, sum(x V)/sum(V);
  T_e             the zone value against the volume average and the
                  n_e^2-weighted average (the temperature that weights the
                  recombination lines);
  lines           luminosities of _lines.txt (the zone's emissivity times
                  its volume against the sum over the cells);
  photons         star photons absorbed by H0, He0 and He+ (the ledger of
                  the final pass, absorption_ledger = .true.); for the
                  hydrogen-only runs also the H I Lyman continuum of
                  recombinations to n = 1 (ledger row dif1 HI): emitted,
                  absorbed and escaped.
The abscissa is Tau_LyEdge of the zone run: 2 r n_H x_HI sigma_HI(13.598 eV)
on its single state, the diagnostic the code writes for every clump.
"""
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools", "python"))
from mochii_output import RatesData, read_lines_table  # noqa: E402

DENSITIES = (10, 100, 1000, 1500, 2000, 3000, 10000)
ZS = -0.4                      # star position on the z axis [pc]
# (label, elem, stage, vacuum wavelength [A]); the doublets are summed
LINES = [("Hbeta", "h", 1, (4862.70,)),
         ("HeI 5876", "he", 1, (5877.27,)),
         ("[OIII] 5007", "o", 3, (5008.24,)),
         ("[OII] 3726+29", "o", 2, (3727.09, 3729.84)),
         ("[NII] 6584", "n", 2, (6585.27,)),
         ("[SII] 6716+31", "s", 2, (6718.29, 6732.67)),
         ("[SIII] 9531", "s", 3, (9532.25,))]


def read_log(path):
    """Final-pass ledger of the star, convergence line, execution time."""
    out = {"converged_after": None, "minutes": None, "not_converged": False}
    in_final = False
    for ln in open(path):
        if ln.startswith(" LEDGER: source"):
            in_final = "[final pass]" in ln
        elif in_final and ln.startswith(" LEDGER: star    "):
            v = [float(t) for t in ln[17:].split()]
            out.update(Q_star=v[0], abs_H0=v[1], abs_He0=v[2], abs_Hep=v[3],
                       escaped=v[6])
        elif in_final and ln.startswith(" LEDGER: dif1 HI "):
            v = [float(t) for t in ln[17:].split()]
            out.update(dif1_emitted=v[0], dif1_H0=v[1], dif1_escaped=v[6])
        m = re.match(r"\s+(?:converged|stopped on the Monte Carlo floor) after\s+(\d+) iterations", ln)
        if m:
            out["converged_after"] = int(m.group(1))
        m = re.match(r"Total Execution Time\s+:\s+([0-9.]+) mins", ln)
        if m:
            out["minutes"] = float(m.group(1))
        if "did NOT converge" in ln:
            out["not_converged"] = True
    return out


def line_luminosities(path):
    rows = read_lines_table(path)
    out = {}
    for lab, el, stg, wls in LINES:
        tot = 0.0
        for wl in wls:
            cand = [r for r in rows if r["elem"] == el and r["stage"] == stg
                    and abs(r["wl"] - wl) < 1.0]
            if not cand:
                tot = np.nan
                break
            tot += cand[0]["L"]
        out[lab] = tot
    return out


def gas_state(base):
    r = RatesData(os.path.join(HERE, base + "_rates.h5"))
    gas = r.fields["n_H"] > 0.0
    vol = (r.size[gas] * r.dist_cm)**3
    if r.grid_type == "clump":
        vol = vol * np.pi / 6.0
    st = {k: v[gas] for k, v in r.fields.items()}
    st["vol"] = vol
    st["xyz"] = r.xyz[:, gas]
    st["size"] = r.size[gas]
    return st


def averages(st):
    v = st["vol"]
    w2 = st["n_e"]**2 * v
    return dict(V=v.sum(), x_HII=(st["x_HII"] * v).sum() / v.sum(),
                x_HeII=(st["x_HeII"] * v).sum() / v.sum(),
                T_V=(st["T_e"] * v).sum() / v.sum(),
                T_ne2=(st["T_e"] * w2).sum() / w2.sum())


def measure(n, prefix=""):
    """Zone and resolved numbers at density n (a dict); prefix "" for the
    runs with metals and solve_te, "h" for the hydrogen-only runs at
    T_e = 1e4 K."""
    t = f"{n:05d}"
    out = {"n_H": n, "prefix": prefix}
    for kind in ("zone", "car"):
        base = f"{prefix}{kind}_n{t}"
        st = gas_state(base)
        d = averages(st)
        d.update(read_log(os.path.join(HERE, base + ".log")))
        d["lines"] = line_luminosities(os.path.join(HERE, base + "_lines.txt"))
        d["tau"] = float(st["Tau_LyEdge"].max()) if kind == "zone" else np.nan
        d["state"] = st
        out[kind] = d
    out["tau"] = out["zone"]["tau"]
    return out


def table_state(results):
    """State of the zone against the resolved run.  Helium columns only
    when the runs carry helium (not the hydrogen-only set)."""
    he = results[0]["prefix"] != "h"
    out = [f"{'n_H':>6s} {'tau_zone':>9s} {'x_HII z':>8s} {'x_HII c':>8s}"
           + (f" {'x_HeII z':>8s} {'x_HeII c':>8s}" if he else "") +
           f" {'T_e z':>7s} {'<T>_V c':>7s}"
           f" {'<T>ne2 c':>8s} {'abs z':>10s} {'abs c':>10s} {'abs z/c':>8s}"
           f" {'V z/c':>8s} {'iter z':>6s} {'iter c':>6s} {'min z':>6s}"
           f" {'min c':>6s}"]
    for m in results:
        z, c = m["zone"], m["car"]
        az = z["abs_H0"] + z["abs_He0"] + z["abs_Hep"]
        ac = c["abs_H0"] + c["abs_He0"] + c["abs_Hep"]
        iz = z["converged_after"] or "no"
        ic = c["converged_after"] or "no"
        out.append(f"{m['n_H']:6d} {m['tau']:9.3e} {z['x_HII']:8.5f}"
                   f" {c['x_HII']:8.5f}"
                   + (f" {z['x_HeII']:8.5f} {c['x_HeII']:8.5f}" if he else "") +
                   f" {z['T_V']:7.0f} {c['T_V']:7.0f} {c['T_ne2']:8.0f}"
                   f" {az:10.4e} {ac:10.4e} {az / ac:8.4f}"
                   f" {z['V'] / c['V']:8.5f} {iz!s:>6s} {ic!s:>6s}"
                   f" {z['minutes']:6.2f} {c['minutes']:6.2f}")
    return "\n".join(out)


def table_lines(results):
    labs = [lab for lab, *_ in LINES
            if np.isfinite(results[0]["zone"]["lines"][lab])]
    out = [f"{'n_H':>6s} {'tau_zone':>9s} " +
           " ".join(f"{lab:>14s}" for lab in labs)]
    out.append(" " * 17 + "L(zone)/L(resolved) - 1")
    for m in results:
        out.append(f"{m['n_H']:6d} {m['tau']:9.3e} " + " ".join(
            f"{m['zone']['lines'][lab] / m['car']['lines'][lab] - 1:+14.4f}"
            for lab in labs))
    return "\n".join(out)


def table_balance(results):
    """Hydrogen-only runs: the hydrogen recombinations that make Balmer
    photons.  In ionization equilibrium the recombinations to all levels
    equal the absorptions of star and diffuse photons by H0; those to
    n >= 2 (the case-B count, which L(H beta) follows at fixed T_e) are
    that sum minus the Lyman-continuum photons emitted (ledger dif1 HI).
    A diffuse Lyman-continuum photon that leaves the gas is a
    recombination that is not repaid by an ionization inside it."""
    out = [f"{'n_H':>6s} {'run':>5s} {'star abs':>10s} {'LyC emit':>10s}"
           f" {'LyC esc':>10s} {'esc/emit':>8s} {'N_B':>10s}"]
    for m in results:
        nb = {}
        for kind in ("zone", "car"):
            d = m[kind]
            nb[kind] = d["abs_H0"] + d["dif1_H0"] - d["dif1_emitted"]
            out.append(f"{m['n_H']:6d} {kind:>5s} {d['abs_H0']:10.4e}"
                       f" {d['dif1_emitted']:10.4e} {d['dif1_escaped']:10.4e}"
                       f" {d['dif1_escaped'] / d['dif1_emitted']:8.4f}"
                       f" {nb[kind]:10.4e}")
        lz = m["zone"]["lines"]["Hbeta"] / m["car"]["lines"]["Hbeta"]
        out.append(f"{'':6s} {'':>5s} N_B zone/car = {nb['zone'] / nb['car']:.4f},"
                   f" L(Hb) zone/car = {lz:.4f}")
    return "\n".join(out)


def oxygen_stages(base):
    """Volume-mean fractions of O0 ... O6+ over the gas leaves of a run."""
    import h5py
    with h5py.File(os.path.join(HERE, base + "_rates.h5"), "r") as f:
        nh = f["n_H/data"][:]
        xo = f["x_o_stages/data"][:]
    if xo.shape[-1] != nh.size:
        xo = xo.T
    st = gas_state(base)
    return (xo[:, nh > 0] * st["vol"]).sum(axis=1) / st["vol"].sum()


def table_sampling(bases=("zone_n00010", "car_n00010", "car_n00010_2p23")):
    """The n_H = 10 cm^-3 clump: the single zone against the resolved run
    with 2^20 and 2^23 packets.  Gamma_HeII of the cells: volume mean and
    median; a median far below the mean says that the photons above
    54.4 eV reach only a few cells in one iteration."""
    out = [f"{'run':16s} {'x_HeII':>7s} {'x_HeIII':>7s} {'<T>_V':>7s}"
           f" {'O+':>6s} {'O2+':>6s} {'O3+':>6s} {'G_HeII mean':>11s}"
           f" {'G_HeII med':>11s} {'L(Hb)':>10s} {'L[OIII]':>10s}"
           f" {'L[OII]':>10s} {'iter':>5s} {'min':>6s}"]
    for b in bases:
        if not os.path.exists(os.path.join(HERE, b + "_rates.h5")):
            continue
        st = gas_state(b)
        v = st["vol"]
        xo = oxygen_stages(b)
        lg = read_log(os.path.join(HERE, b + ".log"))
        li = line_luminosities(os.path.join(HERE, b + "_lines.txt"))
        g = st["Gamma_HeII"]
        out.append(f"{b:16s} {(st['x_HeII'] * v).sum() / v.sum():7.4f}"
                   f" {(st['x_HeIII'] * v).sum() / v.sum():7.4f}"
                   f" {(st['T_e'] * v).sum() / v.sum():7.0f}"
                   f" {xo[1]:6.4f} {xo[2]:6.4f} {xo[3]:6.4f}"
                   f" {(g * v).sum() / v.sum():11.3e} {np.median(g):11.3e}"
                   f" {li['Hbeta']:10.4e} {li['[OIII] 5007']:10.4e}"
                   f" {li['[OII] 3726+29']:10.4e}"
                   f" {lg['converged_after'] or 'no'!s:>5s} {lg['minutes']:6.2f}")
    return "\n".join(out)


def figure_lines(results, ax=None):
    import matplotlib.pyplot as plt
    if ax is None:
        fig, ax = plt.subplots(figsize=(5.2, 3.6), constrained_layout=True)
    tau = np.array([m["tau"] for m in results])
    for k, (lab, *_) in enumerate(LINES):
        r = np.array([m["zone"]["lines"][lab] / m["car"]["lines"][lab]
                      for m in results])
        if not np.isfinite(r).any():
            continue
        ax.plot(tau, r, "o-", ms=3.5, lw=1, color=f"C{k}", label=lab)
    ax.axhline(1.0, color="0.5", lw=0.6)
    ax.axvline(1.0, color="0.5", lw=0.6, ls=":")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$\tau_{\rm Ly\,edge}$ of the single zone")
    ax.set_ylabel(r"$L_{\rm zone}/L_{\rm resolved}$")
    ax.legend(frameon=False, fontsize=7, ncol=2)
    return ax


def figure_state(results, axs=None):
    import matplotlib.pyplot as plt
    if axs is None:
        fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.2),
                                constrained_layout=True)
    tau = np.array([m["tau"] for m in results])
    axs[0].plot(tau, [m["zone"]["x_HII"] for m in results], "o-",
                label=r"zone $x_{\rm HII}$")
    axs[0].plot(tau, [m["car"]["x_HII"] for m in results], "s--",
                mfc="none", label=r"resolved $\langle x_{\rm HII}\rangle_V$")
    if results[0]["prefix"] != "h":
        axs[0].plot(tau, [m["zone"]["x_HeII"] for m in results], "^-",
                    label=r"zone $x_{\rm HeII}$")
        axs[0].plot(tau, [m["car"]["x_HeII"] for m in results], "v--",
                    mfc="none",
                    label=r"resolved $\langle x_{\rm HeII}\rangle_V$")
    axs[0].set_ylabel("ionized fraction")
    axs[1].plot(tau, [m["zone"]["T_V"] for m in results], "o-",
                label=r"zone $T_e$")
    axs[1].plot(tau, [m["car"]["T_V"] for m in results], "s--", mfc="none",
                label=r"resolved $\langle T_e\rangle_V$")
    axs[1].plot(tau, [m["car"]["T_ne2"] for m in results], "d:", mfc="none",
                label=r"resolved $\langle T_e\rangle_{n_e^2}$")
    axs[1].set_ylabel(r"$T_e$ [K]")
    for ax in axs:
        ax.set_xscale("log")
        ax.set_xlabel(r"$\tau_{\rm Ly\,edge}$ of the single zone")
        ax.legend(frameon=False, fontsize=7)
    return axs


def figure_axis(results, ax=None):
    """x_HII of the resolved cells on the star-clump axis, zone value dashed."""
    import matplotlib.pyplot as plt
    if ax is None:
        fig, ax = plt.subplots(figsize=(5.2, 3.6), constrained_layout=True)
    for k, m in enumerate(results):
        st = m["car"]["state"]
        h = 0.5 * st["size"][0]
        on = (np.abs(st["xyz"][0]) < h) & (np.abs(st["xyz"][1]) < h)
        if not on.any():          # even grid: the axis runs along cell faces
            on = (np.abs(st["xyz"][0] - h) < h) & (np.abs(st["xyz"][1] - h) < h)
        z = st["xyz"][2][on]
        o = np.argsort(z)
        ax.plot(z[o] - ZS, st["x_HII"][on][o], "-", color=f"C{k}", lw=1.2,
                label=rf"$n_{{\rm H}} = {m['n_H']}$")
        ax.axhline(m["zone"]["x_HII"], color=f"C{k}", ls="--", lw=0.8)
    ax.set_xlabel("distance from the star along the axis [pc]")
    ax.set_ylabel(r"$x_{\rm HII}$ (resolved, cells on the axis)")
    ax.legend(frameon=False, fontsize=7)
    return ax


def available(prefix):
    """measure() for every density whose two runs have finished."""
    return [measure(n, prefix) for n in DENSITIES
            if all(os.path.exists(os.path.join(HERE,
                   f"{prefix}{k}_n{n:05d}_lines.txt")) for k in ("zone", "car"))]


# --------------------------------------------------------------------------
# line images and line-ratio maps (intrinsic emission)
# --------------------------------------------------------------------------
LINE_RUNS = [("zone n1000", "zone_n01000"), ("grid n1000", "car_n01000"),
             ("zone n3000", "zone_n03000"), ("grid n3000", "car_n03000"),
             ("H only: zone n3000", "hzone_n03000"),
             ("H only: grid n3000", "hcar_n03000")]
# zone: the clump medium; grid: the 112^3 'car' run.  Seen along +x: image
# plane (y, z), the star below the clump at z = -0.4 pc.
LINE_STYLE = dict(dyn=1.0e4, mask_frac=1.0e-3)   # image range, ratio mask
LINE_VIEW = dict(axis="x", npix=128, bounds=(-0.11, 0.11))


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
    """Writes sz_line_images.png (line images) and sz_line_ratio_maps.png
    (ratio maps) into out_dir when given; returns the two figures."""
    import line_maps
    o1 = o2 = None
    if out_dir is not None:
        o1 = os.path.join(out_dir, "sz_line_images.png")
        o2 = os.path.join(out_dir, "sz_line_ratio_maps.png")
    return (line_maps.draw_line_images(images, out=o1,
                                       dyn=LINE_STYLE["dyn"]),
            line_maps.draw_ratio_maps(images, out=o2,
                                      mask_frac=LINE_STYLE["mask_frac"]))


def write_figures(results, prefix, names=("lines", "axis", "state"),
                  out_dir=HERE):
    """Draws figure_<name> of ``results`` for each of ``names`` and writes
    sz_<prefix><name>.png into out_dir (dpi 150); prefix 'h' for the
    hydrogen-only set, '' for the full one.  Returns the figures."""
    figs = []
    for name in names:
        ax = np.ravel({"lines": figure_lines, "axis": figure_axis,
                       "state": figure_state}[name](results))[0]
        ax.figure.savefig(os.path.join(out_dir, f"sz_{prefix}{name}.png"),
                          dpi=150)
        figs.append(ax.figure)
    return figs


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for prefix, title in (("h", "hydrogen only, T_e = 1e4 K"),
                          ("", "H, He, C, N, O, Ne, S, solve_te")):
        res = available(prefix)
        if not res:
            continue
        print(f"--- {title}")
        print(table_state(res))
        print()
        print(table_lines(res))
        print()
        if prefix == "h":
            print(table_balance(res))
            print()
        for fig in write_figures(res, prefix):
            plt.close(fig)
    print(table_sampling())

    import line_maps
    images, checks = emission_line_images()
    print()
    line_maps.report(images, checks, LINE_STYLE["mask_frac"])
    for fig in draw_emission_line_images(images, out_dir=HERE):
        plt.close(fig)


if __name__ == "__main__":
    main()
