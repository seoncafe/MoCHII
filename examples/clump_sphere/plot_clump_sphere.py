#!/usr/bin/env python3
"""State of each clump against its distance from the central source.

Reads clump_sphere_rates.h5 (and clump_table_rates.h5 when present) through
tools/python/mochii_output.py and draws, for every clump, the ionized
hydrogen fraction x_HII and the electron temperature T_e against the
distance d of its center from the source, colored by Tau_LyEdge, the H I
optical depth of the clump along its diameter at 13.598 eV.  In an
illuminated clump Tau_LyEdge >> 1 indicates that the H-ionizing field may be
absorbed in a skin the single uniform zone does not resolve; a shadowed
neutral clump has a large value as well, and a small value alone does not make
one zone adequate (helium edges, dust, and the variation of the field across
a clump near a source also matter; Physics document, Section "Clump
medium").

It also prints the realized filling factors, the line luminosity of H-beta
summed over the clumps with the sphere volumes (EmisData), and the
comparison of the two runs.

    python3 plot_clump_sphere.py [--out clump_sphere.png]
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools", "python"))
from mochii_output import (EmisData, RatesData, read_sections,  # noqa: E402
                           file_keyword, read_lines_table)


def clump_table(rates):
    """Distance [code length], radius, and the state fields of each clump."""
    d = np.sqrt((rates.xyz**2).sum(axis=0))
    return d, 0.5 * rates.size


def summary(base):
    """Print the medium keywords and a few measured quantities of one run."""
    path = os.path.join(HERE, base + "_rates.h5")
    r = RatesData(path)
    sec = read_sections(path)
    d, rc = clump_table(r)
    tau = r.fields["Tau_LyEdge"]
    print(f"{base}: GRIDTYPE = {r.grid_type}, "
          f"N_CLUMPS = {file_keyword(sec, 'N_CLUMPS')}, "
          f"F_VOL = {file_keyword(sec, 'F_VOL'):.6f}, "
          f"F_AREA = {file_keyword(sec, 'F_AREA'):.6f}")
    # realized directional average of the number of clumps on a radial
    # line: sum of the solid angles of the clumps seen from the center / 4pi
    omega = 0.5 * (1.0 - np.sqrt(1.0 - (rc / d)**2))
    print(f"  sum Omega_i/(4 pi) = {omega.sum():.6f}")
    print(f"  Tau_LyEdge: min {tau.min():.3g}, median {np.median(tau):.3g}, "
          f"max {tau.max():.3g}; {np.count_nonzero(tau > 1)} of {tau.size} "
          f"clumps above 1")
    vol = (np.pi / 6.0) * (r.size * r.dist_cm)**3
    xh = r.fields["x_HII"]
    print(f"  volume-mean x_HII = {np.sum(xh * vol) / vol.sum():.4f}, "
          f"clumps with x_HII > 0.5: {np.count_nonzero(xh > 0.5)}")
    emis = EmisData(os.path.join(HERE, base + "_emis.h5"))
    lhb = emis.line_luminosity("h", 4861.)
    rows = read_lines_table(os.path.join(HERE, base + "_lines.txt"))
    print(f"  L(H beta) from the emissivities and the sphere volumes = "
          f"{lhb:.6e} erg/s")
    return r, d, rc, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(HERE, "clump_sphere.png"),
                    help="output figure (.png or .pdf)")
    args = ap.parse_args()

    plt.rcParams.update({"text.usetex": True, "font.family": "serif",
                         "font.size": 10})
    r, d, rc, _ = summary("clump_sphere")
    have_table = os.path.exists(os.path.join(HERE, "clump_table_rates.h5"))
    if have_table:
        r2, d2, _, _ = summary("clump_table")

    pc = 1.0   # the example works in pc (distance_unit = 'pc')
    tau = np.maximum(r.fields["Tau_LyEdge"], 1e-3)
    order = np.argsort(tau)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1), sharex=True,
                            constrained_layout=True)
    kw = dict(c=np.log10(tau[order]), cmap="viridis", s=14,
              vmin=np.floor(np.log10(tau.min())),
              vmax=np.ceil(np.log10(tau.max())), edgecolors="none")
    axs[0].scatter(d[order] * pc, r.fields["x_HII"][order], **kw)
    if have_table:
        axs[0].scatter(d2 * pc, r2.fields["x_HII"], s=16, facecolors="none",
                       edgecolors="0.4", linewidths=0.5,
                       label=r"table, \texttt{laursen09\_live}")
        axs[0].legend(loc="lower left", frameon=False, fontsize=8)
    axs[0].set_ylabel(r"$x_{\rm HII}$ of the clump")
    axs[0].set_ylim(-0.03, 1.03)
    sc = axs[1].scatter(d[order] * pc, r.fields["T_e"][order], **kw)
    axs[1].set_ylabel(r"$T_e$ of the clump [K]")
    for ax in axs:
        ax.set_xlabel(r"distance of the clump center $d$ [pc]")
    cb = fig.colorbar(sc, ax=axs, pad=0.01)
    cb.set_label(r"$\log_{10}\,\tau_{\rm Ly\,edge}$ (diameter)")
    fig.savefig(args.out, dpi=150)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
