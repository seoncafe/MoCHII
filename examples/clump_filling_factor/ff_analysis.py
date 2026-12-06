#!/usr/bin/env python3
"""Measurements of examples/clump_filling_factor, shared by the notebook.

clump_filling_factor.ipynb imports these functions and shows the tables and
the figures; run as a script, this file prints the same tables and writes
the same figures (PNG) without Jupyter:

    python3 ff_analysis.py

Inputs are the outputs of run.sh: <base>_rates.h5, <base>_lines.txt,
<base>.log (the photon ledger, absorption_ledger = .true., and the
convergence line) and <base>_emis.h5 (the line emissivities).

Definitions (README.md, "Measured quantities"):

  Q_star   photons/s emitted by the star in 13.598-100 eV, the 'star' row
           of the ledger of the final pass (the log; MoCHII integrates the
           blackbody of the input).
  Q_H,eff  case-B hydrogen recombinations per second, from the ledger:
           star photons absorbed by H0 + diffuse photons of the helium
           channels absorbed by H0 - H I continuum photons absorbed by He0
           - H I continuum photons that escape.  In equilibrium
           alpha_B sum(n_e n_p V) equals it.
  R_S      [3 Q/(4 pi eps n_H^2 alpha_B)]^(1/3) (+ rmin^3 inside the
           bracket for the empty center), the classical Stromgren radius of
           a medium of filling factor eps; R_S,cl with Q = Q_star and
           n_e = n_p = n_H, R_S,eff with Q = Q_H,eff and the measured
           eta = sum(n_e n_p V)/sum(n_p^2 V) as n_e/n_p.
  R_eq     [3 sum_i x_HII,i V_i/(4 pi F_VOL) + rmin^3]^(1/3): the radius of
           the sphere that holds the ionized clump volume at the realized
           filling factor F_VOL (1 for the smooth 'car' sphere, rmin = 0).
  R_50     where the volume-weighted mean x_HII of the clumps in shells of
           width R_S,cl/40 first falls below 0.5 outward (linear between
           shell centers).  R_90 and R_10: the same at 0.9 and 0.1; their
           difference is the width of the transition.
  lambda   4 r_c/(3 eps), the mean free path between clumps.
"""
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools", "python"))
from mochii_output import (EmisData, RatesData, file_keyword,  # noqa: E402
                           read_lines_table, read_sections)

PC_CM = 3.0856775814913673e18        # cm in one pc (define.f90 pc2cm)
N_H = 1000.0                         # clump_nH and nH_const [cm^-3]
R_CLUMP = 0.01                       # clump_radius [pc]
HBETA_ERG = 6.62607015e-27 * 2.99792458e10 / 4862.70e-8   # h c / lambda (vacuum)
HHE_RUNS = [("hhe_eps1", 1.0), ("hhe_eps030", 0.30), ("hhe_eps010", 0.10),
            ("hhe_eps003", 0.03), ("hhe_eps001", 0.01)]
METAL_RUNS = [("metal_eps1", 1.0), ("metal_eps010", 0.10)]


# ---------------------------------------------------------------------------
# atomic data the code itself uses (so the comparison tests the geometry)
# ---------------------------------------------------------------------------
def alpha_b_hii(T=1.0e4):
    """Case-B H II recombination coefficient [cm^3/s] of MoCHII at T [K]:
    the table src/hydrogenic_recombination_data.inc (Storey & Hummer 1991
    cascade), interpolated linearly in log-log (the code uses a cubic; at
    the table node log T = 4 the two agree)."""
    txt = open(os.path.join(ROOT, "src",
                            "hydrogenic_recombination_data.inc")).read()

    def block(pattern):
        m = re.search(pattern + r"\s*/(.*?)/", txt, re.S)
        return np.array([float(v.replace("_wp", ""))
                         for v in re.findall(r"[-0-9.E+]+_wp", m.group(1))])
    lt = block(r"data\s+hyd_logT")
    la = block(r"data\s+hyd_logaB\(:,\s*1\)")
    return 10.0**np.interp(np.log10(T), lt, la)


def hbeta_coefficient(T=1.0e4, ne=1.0e3):
    """4 pi j(H beta)/(n_e n_p) [erg cm^3/s] from data/atomic/sh95_hi_caseB.txt
    (Storey & Hummer 1995 case B, the table the code's _lines.txt uses),
    bilinear in (log T, log n_e)."""
    lines = open(os.path.join(ROOT, "data", "atomic",
                              "sh95_hi_caseB.txt")).read().splitlines()
    Tg = ng = None
    for k, ln in enumerate(lines):
        if ln.startswith("T "):
            Tg = np.array(ln.split()[1:], float)
        elif ln.startswith("NE "):
            ng = np.array(ln.split()[1:], float)
        elif ln.startswith("LINE Hbeta"):
            tab = np.array([lines[k + 1 + i].split() for i in range(Tg.size)],
                           float)
            break
    lT, ln_ = np.log10(Tg), np.log10(ng)
    row = np.array([np.interp(np.log10(ne), ln_, np.log10(tab[i]))
                    for i in range(Tg.size)])
    return 10.0**np.interp(np.log10(T), lT, row)


# ---------------------------------------------------------------------------
# the log: photon ledger of the final pass, convergence, wall time
# ---------------------------------------------------------------------------
def read_log(base):
    """Ledger of the final pass [photons/s] and the convergence record."""
    path = os.path.join(HERE, base + ".log")
    text = open(path).read().splitlines()
    out = {"ledger": {}, "converged_after": None, "minutes": None}
    hist = {"it": [], "d_x": [], "s_x": [], "d_he": [], "s_he": []}
    in_final = False
    for ln in text:
        m = re.match(r"\s+iteration\s+(\d+): max", ln)
        if m:
            hist["it"].append(int(m.group(1)))
        m = re.match(r"\s+signed vol delta \(x_HII, He0-He\+, He\+-He2\+\) =\s+(\S+)\s+(\S+)", ln)
        if m:
            hist["s_x"].append(float(m.group(1)))
            hist["s_he"].append(float(m.group(2)))
        m = re.match(r"\s+fixed point\s+(x_HII|He0-He\+)\s*: d =\s+(\S+),", ln)
        if m:
            hist["d_x" if m.group(1) == "x_HII" else "d_he"].append(
                float(m.group(2)))
        if ln.startswith(" LEDGER: source"):
            in_final = "[final pass]" in ln
            continue
        if in_final and ln.startswith(" LEDGER: "):
            name = ln[9:17].strip()
            v = [float(t) for t in ln[17:].split()]
            out["ledger"][name] = dict(emitted=v[0], H0=v[1], He0=v[2],
                                       Hep=v[3], metals=v[4], dust=v[5],
                                       escaped=v[6], lost=v[7])
        m = re.match(r"\s+(?:converged|stopped on the Monte Carlo floor) after\s+(\d+) iterations", ln)
        if m:
            out["converged_after"] = int(m.group(1))
        m = re.match(r"Total Execution Time\s+:\s+([0-9.]+) mins", ln)
        if m:
            out["minutes"] = float(m.group(1))
    out["history"] = {k: np.array(v) for k, v in hist.items()}
    out["not_converged_warning"] = any("did NOT converge" in ln for ln in text)
    led = out["ledger"]
    star = led["star"]
    out["Q_star"] = star["emitted"]
    out["f_esc_star"] = star["escaped"] / star["emitted"]
    q = star["H0"]
    for name, row in led.items():
        if name.startswith("dif") and not name.startswith("dif1"):
            q += row["H0"]
    if "dif1 HI" in led:
        q -= led["dif1 HI"]["He0"] + led["dif1 HI"]["escaped"]
    out["Q_H_eff"] = q
    return out


def drift_summary(hist, nwin=24):
    """Net change of the ionized volume over the last nwin iterations.

    s_x of the log is the signed volume-weighted step of x_HII, normalized
    like d_x, so sum(s_x) over the window is the relative change of
    sum(x_HII V) and one third of it the relative change of R_eq.  t is the
    Student statistic of the mean step (|mean|/(sigma/sqrt(nwin))); t < 2.07
    (two-sided 95% for 23 degrees of freedom) means no drift the window
    resolves.  Returns (last d_x, last d_He, sum s_x, t).
    """
    sx = hist["s_x"][-nwin:]
    t = abs(sx.mean()) / (sx.std(ddof=1) / np.sqrt(sx.size))
    return hist["d_x"][-1], hist["d_he"][-1], sx.sum(), t


def wall_times():
    """{base: (exit code, wall seconds)} from walltime.txt written by run.sh."""
    out = {}
    path = os.path.join(HERE, "walltime.txt")
    if os.path.exists(path):
        for ln in open(path):
            t = ln.split()
            out[t[0]] = (int(t[1].split("=")[1]), int(t[2].split("=")[1]))
    return out


# ---------------------------------------------------------------------------
# the state: radii of the ionized region
# ---------------------------------------------------------------------------
def load_state(base):
    """Positions [pc], volumes [cm^3] and state of the gas leaves of a run."""
    path = os.path.join(HERE, base + "_rates.h5")
    r = RatesData(path)
    sec = read_sections(path)
    gas = r.fields["n_H"] > 0.0
    d = np.sqrt((r.xyz**2).sum(axis=0))[gas]
    vol = (r.size[gas] * r.dist_cm)**3
    if r.grid_type == "clump":
        vol *= np.pi / 6.0
        f_vol = float(file_keyword(sec, "F_VOL"))
        rmin = float(file_keyword(sec, "RMIN"))
    else:
        f_vol, rmin = 1.0, 0.0
    st = {k: v[gas] for k, v in r.fields.items()}
    return dict(base=base, d=d, vol=vol, f_vol=f_vol, rmin=rmin,
                grid_type=r.grid_type, nleaf=int(gas.sum()), **st)


def stromgren_radius(Q, eps, rmin=0.0, eta=1.0, T=1.0e4):
    """[3 Q/(4 pi eps eta n_H^2 alpha_B) + rmin^3]^(1/3) in pc."""
    v = 3.0 * Q / (4.0 * np.pi * eps * eta * N_H**2 * alpha_b_hii(T))
    return (v / PC_CM**3 + rmin**3)**(1.0 / 3.0)


def crossing(dc, prof, level):
    """First outward d where the profile falls below level after its peak."""
    i0 = int(np.nanargmax(prof))
    for i in range(i0, prof.size - 1):
        a, b = prof[i], prof[i + 1]
        if np.isfinite(a) and np.isfinite(b) and a >= level > b:
            return dc[i] + (a - level) / (a - b) * (dc[i + 1] - dc[i])
    return np.nan


def radial_profile(st, width):
    """Volume-weighted mean x_HII in shells of the given width [pc]."""
    edges = np.arange(0.0, st["d"].max() + width, width)
    k = np.digitize(st["d"], edges) - 1
    vx = np.bincount(k, st["x_HII"] * st["vol"], edges.size)
    vv = np.bincount(k, st["vol"], edges.size)
    with np.errstate(invalid="ignore", divide="ignore"):
        prof = vx / vv
    return 0.5 * (edges[:-1] + edges[1:]), prof[:-1]


def measure(base, eps):
    """All the numbers of one H + He run (a dict)."""
    lg = read_log(base)
    st = load_state(base)
    Q, Qe = lg["Q_star"], lg["Q_H_eff"]
    ne_np = st["n_e"] * st["n_H"] * st["x_HII"]
    eta = (ne_np * st["vol"]).sum() / ((st["n_H"] * st["x_HII"])**2
                                       * st["vol"]).sum()
    rs_cl = stromgren_radius(Q, eps, st["rmin"])
    rs_eff = stromgren_radius(Qe, eps, st["rmin"], eta)
    v_ion = (st["x_HII"] * st["vol"]).sum()
    r_eq = (3.0 * v_ion / (4.0 * np.pi * st["f_vol"]) / PC_CM**3
            + st["rmin"]**3)**(1.0 / 3.0)
    dc, prof = radial_profile(st, rs_cl / 40.0)
    r50, r90, r10 = (crossing(dc, prof, lv) for lv in (0.5, 0.9, 0.1))
    rows = read_lines_table(os.path.join(HERE, base + "_lines.txt"))
    lhb = [r_["L"] for r_ in rows if r_["label"] == "Hbeta"][0]
    lhb_exp = Qe * hbeta_coefficient(1.0e4, N_H) / alpha_b_hii(1.0e4)
    inner = st["d"] < 0.5 * r50
    shell = (st["d"] >= 0.5 * r50) & (st["d"] < 0.9 * r50)
    tau = st.get("Tau_LyEdge", np.full(st["d"].size, np.nan))
    return dict(base=base, eps=eps, f_vol=st["f_vol"], nleaf=st["nleaf"],
                Q_star=Q, Q_H_eff=Qe, f_esc=lg["f_esc_star"], eta=eta,
                R_S_cl=rs_cl, R_S_eff=rs_eff, R_eq=r_eq, R_50=r50,
                R_90=r90, R_10=r10,
                lam=(4.0 * R_CLUMP / (3.0 * eps)) if eps < 1 else 0.0,
                L_Hb=lhb, L_Hb_exp=lhb_exp,
                tau_inner_med=np.median(tau[inner]),
                tau_shell_med=np.median(tau[shell]),
                tau_shell_p90=np.percentile(tau[shell], 90),
                history=lg["history"],
                converged_after=lg["converged_after"],
                not_converged=lg["not_converged_warning"],
                minutes=lg["minutes"], profile=(dc, prof), state=st)


def table_hhe(results):
    """Text table of the H + He runs."""
    head = (f"{'run':11s} {'eps':>5s} {'F_VOL':>7s} {'N':>8s} {'Q_star':>10s}"
            f" {'Q_H,eff':>10s} {'f_esc':>8s} {'R_S,cl':>7s} {'R_S,eff':>7s}"
            f" {'R_eq':>7s} {'R_50':>7s} {'R_90-R_10':>9s} {'lambda':>7s}"
            f" {'L(Hb)':>10s} {'L/L_exp':>8s} {'tau_in':>8s} {'tau_sh':>8s}"
            f" {'iter':>5s} {'d_x':>8s} {'d_He':>8s} {'dV24/V':>9s} {'t24':>5s}")
    out = [head]
    for m in results:
        it = m["converged_after"] if m["converged_after"] else "no"
        out.append(
            f"{m['base']:11s} {m['eps']:5.2f} {m['f_vol']:7.4f}"
            f" {m['nleaf']:8d} {m['Q_star']:10.4e} {m['Q_H_eff']:10.4e}"
            f" {m['f_esc']:8.2e} {m['R_S_cl']:7.4f} {m['R_S_eff']:7.4f}"
            f" {m['R_eq']:7.4f} {m['R_50']:7.4f}"
            f" {m['R_10'] - m['R_90']:9.4f} {m['lam']:7.4f}"
            f" {m['L_Hb']:10.4e} {m['L_Hb'] / m['L_Hb_exp']:8.4f}"
            f" {m['tau_inner_med']:8.2e} {m['tau_shell_med']:8.2e} {it!s:>5s}"
            + " {:8.2e} {:8.2e} {:+9.2e} {:5.2f}".format(
                *drift_summary(m["history"])))
    return "\n".join(out)


def table_scaling(results):
    """R(eps)/R(1) against eps^(-1/3)."""
    ref = [m for m in results if m["eps"] == 1.0][0]
    out = [f"{'eps':>5s} {'eps^-1/3':>9s} {'R_eq/R_eq(1)':>13s}"
           f" {'R_50/R_50(1)':>13s} {'R_eq/R_S,eff':>13s}"
           f" {'R_50/R_S,eff':>13s} {'R_eq/R_S,cl':>12s}"]
    for m in results:
        out.append(f"{m['eps']:5.2f} {m['eps']**(-1/3):9.4f}"
                   f" {m['R_eq'] / ref['R_eq']:13.4f}"
                   f" {m['R_50'] / ref['R_50']:13.4f}"
                   f" {m['R_eq'] / m['R_S_eff']:13.4f}"
                   f" {m['R_50'] / m['R_S_eff']:13.4f}"
                   f" {m['R_eq'] / m['R_S_cl']:12.4f}")
    return "\n".join(out)


# ---------------------------------------------------------------------------
# the metal runs: density diagnostics against the rms density
# ---------------------------------------------------------------------------
def line_lum(rows, elem, stage, wl):
    """Luminosity of the line of _lines.txt nearest wl [A, vacuum]."""
    cand = [r_ for r_ in rows if r_["elem"] == elem and r_["stage"] == stage]
    r_ = min(cand, key=lambda x: abs(x["wl"] - wl))
    if abs(r_["wl"] - wl) > 1.0:
        raise ValueError(f"no {elem} {stage} line near {wl} A")
    return r_["L"]


def measure_metal(base, eps):
    """[S II] and [O II] densities, the rms density and the recovered eps."""
    import pyneb as pn
    lg = read_log(base)
    st = load_state(base)
    rows = read_lines_table(os.path.join(HERE, base + "_lines.txt"))
    emis = EmisData(os.path.join(HERE, base + "_emis.h5"))
    gas = emis.fields["n_H"] > 0.0
    vol = emis.vol_cm3[gas]
    te = emis.fields["T_e"][gas]
    ne = emis.fields["n_e"][gas]

    def jline(block, wl):
        return emis.emis[block][emis.find_line(block, wl)][gas]

    out = dict(base=base, eps=eps, Q_star=lg["Q_star"],
               f_esc=lg["f_esc_star"],
               converged_after=lg["converged_after"],
               not_converged=lg["not_converged_warning"],
               minutes=lg["minutes"], history=lg["history"],
               nleaf=st["nleaf"], f_vol=st["f_vol"])
    # H beta: luminosity, emission-weighted T_e, the case-B coefficient there
    jhb = jline("h", 4862.7)
    out["L_Hb"] = [r_["L"] for r_ in rows if r_["label"] == "Hbeta"][0]
    out["T_Hb"] = (jhb * te * vol).sum() / (jhb * vol).sum()
    out["hb_coef"] = hbeta_coefficient(out["T_Hb"], N_H)
    # size of the ionized region and the rms density
    rs_cl = stromgren_radius(lg["Q_star"], eps, st["rmin"])
    dc, prof = radial_profile(st, rs_cl / 40.0)
    out["R_50"] = crossing(dc, prof, 0.5)
    v_obs = 4.0 * np.pi / 3.0 * (out["R_50"] * PC_CM)**3
    out["n_rms"] = np.sqrt(out["L_Hb"] / (v_obs * out["hb_coef"]))
    ion = emis.fields["x_HII"][gas] * emis.fields["n_H"][gas]
    out["eta"] = (ne * ion * vol).sum() / (ion**2 * vol).sum()
    # doublets: model ratios, emission-weighted T_e and n_e, pyneb inversion
    for key, el, stg, blk, w1, w2, a1, a2 in (
            ("SII", "s", 2, "s_2", 6718.29, 6732.67, 6716, 6731),
            ("OII", "o", 2, "o_2", 3729.84, 3727.09, 3729, 3726)):
        l1, l2 = line_lum(rows, el, stg, w1), line_lum(rows, el, stg, w2)
        j1, j2 = jline(blk, w1), jline(blk, w2)
        w = (j1 + j2) * vol
        t_w = (w * te).sum() / w.sum()
        n_w = (w * ne).sum() / w.sum()
        atom = pn.Atom(el.upper(), stg)
        n_diag = atom.getTemDen(l1 / l2, tem=t_w, wave1=a1, wave2=a2)
        r_pn = atom.getEmissivity(t_w, n_w, wave=a1) / \
            atom.getEmissivity(t_w, n_w, wave=a2)
        out[key] = dict(ratio=l1 / l2, T_w=t_w, n_e_w=n_w, n_diag=n_diag,
                        ratio_pyneb_at_model=r_pn,
                        eps_est=out["eta"] * out["n_rms"]**2 / n_diag**2)
    return out


def table_metal(results):
    out = [f"{'run':13s} {'eps':>5s} {'T(Hb)':>7s} {'R_50':>7s}"
           f" {'n_rms':>7s} {'line':>5s} {'ratio':>7s} {'pyneb@model':>11s}"
           f" {'T_line':>7s} {'n_e,line':>8s} {'n_diag':>8s} {'eps_est':>8s}"
           f" {'iter':>5s} {'dV24/V':>9s} {'t24':>5s}"]
    for m in results:
        it = m["converged_after"] if m["converged_after"] else "no"
        _, _, dv, t24 = drift_summary(m["history"])
        for key in ("SII", "OII"):
            d = m[key]
            out.append(f"{m['base']:13s} {m['eps']:5.2f} {m['T_Hb']:7.0f}"
                       f" {m['R_50']:7.4f} {m['n_rms']:7.1f} {key:>5s}"
                       f" {d['ratio']:7.4f} {d['ratio_pyneb_at_model']:11.4f}"
                       f" {d['T_w']:7.0f} {d['n_e_w']:8.1f} {d['n_diag']:8.1f}"
                       f" {d['eps_est']:8.4f} {it!s:>5s} {dv:+9.2e}"
                       f" {t24:5.2f}")
    return "\n".join(out)


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------
def figure_profiles(results, ax=None):
    """Shell-mean x_HII against d/R_S,eff, all runs."""
    import matplotlib.pyplot as plt
    if ax is None:
        fig, ax = plt.subplots(figsize=(5.0, 3.4), constrained_layout=True)
    for m in results:
        dc, prof = m["profile"]
        lab = "smooth (car)" if m["eps"] == 1 else rf"$\epsilon = {m['eps']:.2f}$"
        ax.plot(dc / m["R_S_eff"], prof, label=lab, lw=1.2)
    ax.axhline(0.5, color="0.6", lw=0.6, ls=":")
    ax.axvline(1.0, color="0.6", lw=0.6, ls=":")
    ax.set_xlim(0, 1.8)
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel(r"$d / R_{S,\rm eff}(\epsilon)$")
    ax.set_ylabel(r"shell-mean $x_{\rm HII}$ of the gas")
    ax.legend(frameon=False, fontsize=8)
    return ax


def figure_scaling(results, ax=None):
    """R_eq, R_50 and R_S against eps, with the eps^(-1/3) law."""
    import matplotlib.pyplot as plt
    if ax is None:
        fig, ax = plt.subplots(figsize=(4.4, 3.4), constrained_layout=True)
    eps = np.array([m["eps"] for m in results])
    ref = [m for m in results if m["eps"] == 1.0][0]
    e = np.logspace(-2.1, 0.05, 50)
    ax.plot(e, ref["R_eq"] * e**(-1 / 3), color="0.5", lw=1,
            label=r"$R_{\rm eq}(1)\,\epsilon^{-1/3}$")
    ax.plot(eps, [m["R_S_cl"] for m in results], "k+", ms=8,
            label=r"$R_{S,\rm cl}$ ($Q_\star$, $n_e = n_p$)")
    ax.plot(eps, [m["R_S_eff"] for m in results], "x", color="C2", ms=7,
            label=r"$R_{S,\rm eff}$ ($Q_{\rm H,eff}$, $\eta$)")
    ax.plot(eps, [m["R_eq"] for m in results], "o", mfc="none", color="C0",
            label=r"$R_{\rm eq}$")
    ax.plot(eps, [m["R_50"] for m in results], "s", mfc="none", color="C3",
            label=r"$R_{50}$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"filling factor $\epsilon$")
    ax.set_ylabel("radius [pc]")
    ax.legend(frameon=False, fontsize=7)
    return ax


def figure_hbeta(results, ax=None):
    """L(H beta)/Q_star against eps with the case-B expectation."""
    import matplotlib.pyplot as plt
    if ax is None:
        fig, ax = plt.subplots(figsize=(4.4, 3.4), constrained_layout=True)
    eps = np.array([m["eps"] for m in results])
    ax.plot(eps, [m["L_Hb"] / m["Q_star"] for m in results], "o",
            mfc="none", label=r"$L({\rm H}\beta)/Q_\star$ (run)")
    ax.plot(eps, [m["L_Hb_exp"] / m["Q_star"] for m in results], "k+",
            ms=8, label=r"$Q_{\rm H,eff}\,(4\pi j/n_en_p)/\alpha_B/Q_\star$")
    coef = hbeta_coefficient(1.0e4, N_H) / alpha_b_hii(1.0e4)
    ax.axhline(coef, color="0.5", lw=0.8,
               label=r"$(4\pi j/n_en_p)/\alpha_B$ (all photons to H)")
    ax.set_xscale("log")
    ax.set_xlabel(r"filling factor $\epsilon$")
    ax.set_ylabel(r"$L({\rm H}\beta)/Q_\star$ [erg]")
    ax.legend(frameon=False, fontsize=7)
    return ax


def figure_tau(results, ax=None, nmax=20000, seed=1):
    """Tau_LyEdge of the clumps against d/R_50 (a random subsample)."""
    import matplotlib.pyplot as plt
    if ax is None:
        fig, ax = plt.subplots(figsize=(5.0, 3.4), constrained_layout=True)
    rng = np.random.default_rng(seed)
    for k, m in enumerate(results):
        if m["eps"] == 1.0:
            continue
        st = m["state"]
        idx = rng.choice(st["d"].size, min(nmax, st["d"].size), replace=False)
        ax.scatter(st["d"][idx] / m["R_50"],
                   np.maximum(st["Tau_LyEdge"][idx], 1e-4), s=1.5,
                   color=f"C{k}", alpha=0.4, edgecolors="none",
                   label=rf"$\epsilon = {m['eps']:.2f}$", rasterized=True)
    ax.axhline(1.0, color="0.4", lw=0.6, ls=":")
    ax.set_yscale("log")
    ax.set_xlim(0, 1.6)
    ax.set_ylim(1e-4, 1e3)
    ax.set_xlabel(r"$d / R_{50}$")
    ax.set_ylabel(r"$\tau_{\rm Ly\,edge}$ of a clump (diameter)")
    ax.legend(frameon=False, fontsize=7, markerscale=6)
    return ax


# --------------------------------------------------------------------------
# line images, line-ratio maps and radial profiles (intrinsic emission,
# tools/python/line_maps.py); kind 'metal' or 'hhe' selects the runs
# --------------------------------------------------------------------------
LINE_STYLE = dict(dyn=1.0e4, mask_frac=1.0e-3)   # image range, ratio mask
LINE_NPIX = 256
PROFILE_NBIN = 60
# metal: images over +-2.4 pc (both runs in one frame) of the six lines and
# their ratios.  hhe: H I and He I recombination lines only; each run in its
# own frame of +-HHE_IMAGE_HALF R_S(eps), so that the fronts line up (2.5
# holds all the gas of eps = 0.01, rmax = 2.45 R_S), and He I 5876/H beta
# drawn over log ratio HHE_RATIO_RANGE (the pixel percentiles of the other
# maps would give the range to the faint noisy edge).
KINDS = {
    "metal": dict(runs=METAL_RUNS, image_lines=None, ratios=None,
                  profile_lines=None, bounds=(-2.4, 2.4)),
    "hhe": dict(runs=HHE_RUNS, image_lines=("Ha", "HeI"),
                ratios=(("HeI", "Hb", "Hb"),),
                profile_lines=("Ha", "Hb", "HeI"), bounds=None),
}
HHE_IMAGE_HALF = 2.5
HHE_RATIO_RANGE = (-2.5, -0.8)
RS_LABEL = r"/ $R_S(\epsilon)$"


def run_label(eps):
    """'eps 1 (car)' for the smooth sphere (the eps = 1 runs are the 'car'
    spheres), 'eps 0.1' for the clumps."""
    return f"eps {eps:g}" + (" (car)" if eps == 1.0 else "")


def kind_setup(kind):
    """KINDS[kind] with the line_maps defaults filled in."""
    import line_maps
    k = dict(KINDS[kind])
    k["image_lines"] = k["image_lines"] or line_maps.IMAGE_LINES
    k["ratios"] = k["ratios"] or line_maps.RATIOS
    k["profile_lines"] = k["profile_lines"] or line_maps.PROFILE_LINES
    return k


def stromgren_scale(base, eps):
    """R_S(eps) [pc] of the run: stromgren_radius with Q_star of its ledger,
    alpha_B(H, 1e4 K) and its rmin (the R_S,cl of the tables)."""
    path = os.path.join(HERE, base + "_rates.h5")
    sec = read_sections(path)
    rmin = float(file_keyword(sec, "RMIN", 0.0)) if eps < 1 else 0.0
    return stromgren_radius(read_log(base)["Q_star"], eps, rmin)


def emission_line_images(kind="metal"):
    """Intrinsic specific-intensity images seen along +z (the star at the
    center; line_maps.load_runs, built on EmisData.line_map) of the runs of
    ``kind`` and the check of each image's luminosity against
    EmisData.line_luminosity.  Returns (images, checks, scale) with scale =
    {label: R_S(eps) [pc]}."""
    import line_maps
    k = KINDS[kind]
    images, checks, scale = [], [], {}
    for b, eps in k["runs"]:
        rs = stromgren_scale(b, eps)
        lab = run_label(eps)
        bounds = k["bounds"] or (-HHE_IMAGE_HALF * rs, HHE_IMAGE_HALF * rs)
        im, ck = line_maps.load_runs([(lab, os.path.join(HERE, b + "_emis.h5"))],
                                     axis="z", npix=LINE_NPIX, bounds=bounds)
        images += im
        checks += ck
        scale[lab] = rs
    return images, checks, scale


def draw_emission_line_images(images, kind="metal", out_dir=None, scale=None):
    """Writes ff_line_images_<kind>.png and ff_line_ratio_maps_<kind>.png
    into out_dir when given; returns the two figures.  metal: runs in rows,
    radii in pc.  hhe: runs in columns, radii in units of R_S(eps)
    (``scale``, the circle marks R_S)."""
    import line_maps
    k = kind_setup(kind)
    o1 = o2 = None
    if out_dir is not None:
        o1 = os.path.join(out_dir, f"ff_line_images_{kind}.png")
        o2 = os.path.join(out_dir, f"ff_line_ratio_maps_{kind}.png")
    view = (dict(unit_label="[pc]") if kind == "metal" else
            dict(unit_label=r"$x$ " + RS_LABEL, scale=scale,
                 runs_in_columns=True))
    return (line_maps.draw_line_images(images, names=k["image_lines"], out=o1,
                                       dyn=LINE_STYLE["dyn"], **view),
            line_maps.draw_ratio_maps(
                images, ratios=k["ratios"], out=o2,
                mask_frac=LINE_STYLE["mask_frac"],
                log_range=HHE_RATIO_RANGE if kind == "hhe" else None, **view))


def profile_edges(obj):
    """PROFILE_NBIN shells from the star to the outermost gas (pc)."""
    gas = obj.fields["n_H"] > 0.0
    half = 0.5 * obj.size[gas] * (np.sqrt(3.0) if obj.grid_type != "clump"
                                  else 1.0)
    d = np.sqrt((obj.xyz[:, gas]**2).sum(axis=0)) + half
    return np.linspace(0.0, 1.0001 * d.max(), PROFILE_NBIN + 1)


def radial_profile_set(kind="metal"):
    """Profiles about the star of the runs of ``kind`` (EmisData: state and
    lines, projected along +z and in shells).  Returns (profiles, scale)
    with scale = {label: R_S(eps) [pc]}."""
    import line_maps
    k = kind_setup(kind)
    prof, scale = [], {}
    for b, eps in k["runs"]:
        obj = EmisData(os.path.join(HERE, b + "_emis.h5"))
        lab = run_label(eps)
        prof.append((lab, line_maps.radial_profiles(
            obj, profile_edges(obj), lines=k["profile_lines"])))
        scale[lab] = stromgren_scale(b, eps)
    return prof, scale


def draw_radial_profile_set(profiles, kind="metal", out_dir=None, scale=None,
                            extra=None):
    """line_maps.draw_profile_files with the prefix ff and the lines and
    ratios of ``kind``: writes ff_projected_profiles_<kind>_<unit>.png and
    ff_radial_profiles_<kind>_<unit>.png into out_dir when given, unit 'pc'
    or, with scale = {label: R_S(eps)}, 'RS'."""
    import line_maps
    k = kind_setup(kind)
    unit, xl = ("RS", RS_LABEL) if scale else ("pc", "[pc]")
    return line_maps.draw_profile_files(
        profiles, "ff", out_dir, scale, f"_{kind}_{unit}", xl, extra,
        lines=k["image_lines"], ratios=k["ratios"])


def inner_mean(edges, sums, r0, dim):
    """Mean of a profile inside r0 from its bin sums (the profile times the
    annulus area, dim 2, or the shell volume, dim 3): the cumulative sum
    interpolated at r0 over the area or volume of radius r0 (r0 and the
    sizes in the units of edges)."""
    c = np.interp(r0, edges, np.concatenate([[0.0], np.cumsum(sums)]))
    return c / (np.pi * r0**2 if dim == 2 else 4.0 / 3.0 * np.pi * r0**3)


def surface_brightness_summary(profiles, scale, kind="hhe", r0=0.3):
    """H alpha (and He I 5876) of every run in units of R_S(eps):
    L(H alpha) of the shells against <base>_lines.txt; the mean intensity
    I_c inside the projected radius r0 R_S against the smooth run and
    eps^(2/3); the projected half-light radii; the projected radii where the
    annulus intensity falls to 0.5 and 0.1 of I_c; the radii where the shell
    emissivity falls to 0.9 and 0.1 of its mean inside r0 R_S, against the
    shell mean x_HII at 0.9 and 0.1; where x_HeII and x_HII fall below 0.5.
    Prints a table and returns {label: dict}."""
    import line_maps
    out = {}
    for (b, eps), (lab, p) in zip(KINDS[kind]["runs"], profiles):
        rs = scale[lab]
        e, x = p["r_edges"] / rs, p["r_mid"] / rs
        rows = read_lines_table(os.path.join(HERE, b + "_lines.txt"))
        L_txt = [r_["L"] for r_ in rows if r_["label"] == "Halpha"][0]
        L = p["L_shell"]["Ha"].sum()
        I, j = p["I_ann"]["Ha"], p["j_shell"]["Ha"]
        I_c = inner_mean(e, I * np.pi * np.diff(e**2), r0, 2)
        j_c = inner_mean(e, j * (4.0 / 3.0) * np.pi * np.diff(e**3), r0, 3)
        Irel, jrel = I / I_c, j / j_c
        out[lab] = dict(
            eps=eps, R_S=rs, L_Ha=L, L_Ha_txt=L_txt, I_c=I_c,
            b_half=line_maps.half_light_radius(p, "Ha") / rs,
            b_half_HeI=line_maps.half_light_radius(p, "HeI") / rs,
            b_I05=crossing(x, Irel, 0.5), b_I01=crossing(x, Irel, 0.1),
            r_j09=crossing(x, jrel, 0.9), r_j01=crossing(x, jrel, 0.1),
            r_x09=line_maps.state_crossing(p, "x_HII", 0.9) / rs,
            r_x05=line_maps.state_crossing(p, "x_HII", 0.5) / rs,
            r_x01=line_maps.state_crossing(p, "x_HII", 0.1) / rs,
            r_he05=line_maps.state_crossing(p, "x_HeII", 0.5) / rs)
    ref = [v for v in out.values() if v["eps"] == 1.0][0]
    print(f"radii in R_S(eps); I_c: mean H alpha intensity inside "
          f"{r0:g} R_S [erg/s/cm^2/sr]")
    print(f"{'run':12s} {'L(Ha)':>11s} {'/lines-1':>9s} {'I_c':>10s}"
          f" {'I_c/I_c(1)':>10s} {'eps^2/3':>8s} {'b1/2 Ha':>8s}"
          f" {'b1/2 HeI':>8s} {'I=0.5Ic':>8s} {'I=0.1Ic':>8s}"
          f" {'j=0.9jc':>8s} {'j=0.1jc':>8s} {'width j':>8s}"
          f" {'x=0.9':>6s} {'x=0.1':>6s} {'width x':>8s} {'xHII.5':>7s}"
          f" {'xHeII.5':>7s}")
    for lab, v in out.items():
        print(f"{lab:12s} {v['L_Ha']:11.5e} {v['L_Ha'] / v['L_Ha_txt'] - 1:+9.1e}"
              f" {v['I_c']:10.4e} {v['I_c'] / ref['I_c']:10.4f}"
              f" {v['eps']**(2 / 3):8.4f} {v['b_half']:8.4f}"
              f" {v['b_half_HeI']:8.4f} {v['b_I05']:8.4f} {v['b_I01']:8.4f}"
              f" {v['r_j09']:8.4f} {v['r_j01']:8.4f}"
              f" {v['r_j01'] - v['r_j09']:8.4f} {v['r_x09']:6.3f}"
              f" {v['r_x01']:6.3f} {v['r_x01'] - v['r_x09']:8.4f}"
              f" {v['r_x05']:7.4f} {v['r_he05']:7.4f}")
    # a uniform emitting sphere of radius R: I(b) = I(0) (1 - b^2/R^2)^(1/2)
    q = np.linspace(0.0, 1.0, 200001)
    Ir = np.sqrt(1.0 - q**2)
    Ic = (1.0 - (1.0 - r0**2)**1.5) / (1.5 * r0**2)      # mean inside r0, I(0) = 1
    print(f"uniform sphere of radius R: b1/2 = "
          f"{np.sqrt(1.0 - 0.5**(2.0 / 3.0)):.4f} R, I = 0.5 I_c at "
          f"{np.interp(-0.5 * Ic, -Ir, q):.4f} R, I = 0.1 I_c at "
          f"{np.interp(-0.1 * Ic, -Ir, q):.4f} R")
    return out


HHE_FIGURES = {"profiles": figure_profiles, "scaling": figure_scaling,
               "hbeta": figure_hbeta, "tau": figure_tau}


def write_hhe_figures(results, names=tuple(HHE_FIGURES), out_dir=HERE):
    """Draws the H + He figures ``names`` (keys of HHE_FIGURES) and writes
    ff_<name>.png into out_dir (dpi 150); returns the figures."""
    figs = []
    for name in names:
        ax = HHE_FIGURES[name](results)
        ax.figure.savefig(os.path.join(out_dir, f"ff_{name}.png"), dpi=150)
        figs.append(ax.figure)
    return figs


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    hhe = [measure(b, e) for b, e in HHE_RUNS
           if os.path.exists(os.path.join(HERE, b + "_rates.h5"))]
    print(f"alpha_B(H, 1e4 K) = {alpha_b_hii():.5e} cm^3/s;  "
          f"4 pi j(Hb)/(n_e n_p) (1e4 K, 1e3 cm^-3) = "
          f"{hbeta_coefficient():.5e} erg cm^3/s")
    print(table_hhe(hhe))
    print()
    print(table_scaling(hhe))
    for fig in write_hhe_figures(hhe):
        plt.close(fig)
    met = [measure_metal(b, e) for b, e in METAL_RUNS
           if os.path.exists(os.path.join(HERE, b + "_emis.h5"))]
    if met:
        print()
        print(table_metal(met))

    import line_maps
    for kind in ("metal", "hhe"):
        images, checks, scale = emission_line_images(kind)
        print()
        line_maps.report(images, checks, LINE_STYLE["mask_frac"],
                         kind_setup(kind)["ratios"])
        for fig in draw_emission_line_images(images, kind, HERE, scale):
            plt.close(fig)
        del images
        prof, scale = radial_profile_set(kind)
        line_maps.print_profile_checks(prof)
        if kind == "hhe":
            surface_brightness_summary(prof, scale, kind)
        for sc in (None, scale):
            for fig in draw_radial_profile_set(prof, kind, HERE, sc):
                if fig is not None:
                    plt.close(fig)

if __name__ == "__main__":
    main()
