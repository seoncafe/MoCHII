#!/usr/bin/env python3
"""Table and figure of the clump_shadow example.

Runs the same functions as clump_shadow.ipynb (clump_shadow_analysis.py):
the state of the three clumps in the transported and on-the-spot runs, the
estimate of the recombination photons that reach the shadowed clump,
clump_shadow.png, and the intrinsic line images and line-ratio maps
clump_shadow_line_images.png, clump_shadow_line_ratio_maps.png (with the check of the
image luminosities against the emissivities).

    python3 plot_clump_shadow.py [--out clump_shadow.png]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")

from clump_shadow_analysis import (HERE, RUNS, draw_figure, print_estimate,
                                   print_table, read_run, shadow_estimate)
from clump_shadow_analysis import (LINE_STYLE, draw_emission_line_images,
                                   emission_line_images)
import line_maps  # noqa: E402  (tools/python, put on the path above)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(HERE, "clump_shadow.png"))
    args = ap.parse_args()
    runs = {b: read_run(b) for b in RUNS}
    print_table(runs)
    est = shadow_estimate(runs["transported"])
    print_estimate(est)
    draw_figure(runs, est, out=args.out)
    print("wrote", args.out)
    images, checks = emission_line_images()
    line_maps.report(images, checks, LINE_STYLE["mask_frac"])
    draw_emission_line_images(images, out_dir=HERE)
    print("wrote clump_shadow_line_images.png, clump_shadow_line_ratio_maps.png")


if __name__ == "__main__":
    main()
