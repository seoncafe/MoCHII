#!/usr/bin/env python3
"""Measurement table and figure of the clump_escape example.

Runs the same functions as clump_escape.ipynb (clump_escape_analysis.py):
prints the stellar escape fraction of each run next to the uncovered sky of
its realized population, the RSA and independent reference ensembles
(reference_placements.npz, written by clump_escape_analysis.py) and
exp(-f_cov), and writes clump_escape.png; then the intrinsic line images and
line-ratio maps clump_escape_line_images.png, clump_escape_line_ratio_maps.png with
the check of the image luminosities against the emissivities, and the radial
profiles about the star clump_escape_projected_profiles.png,
clump_escape_radial_profiles.png with the check of the shell and annulus sums.

    python3 plot_clump_escape.py [--out clump_escape.png]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")

from clump_escape_analysis import HERE, draw_figure, measurement_table, \
    print_table
from clump_escape_analysis import (radial_profile_set, draw_radial_profile_set)
from clump_escape_analysis import (LINE_STYLE, draw_emission_line_images,
                                   emission_line_images)
import line_maps  # noqa: E402  (tools/python, put on the path above)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(HERE, "clump_escape.png"))
    args = ap.parse_args()
    rows = measurement_table()
    print_table(rows)
    draw_figure(rows, out=args.out)
    print("wrote", args.out)
    images, checks = emission_line_images()
    line_maps.report(images, checks, LINE_STYLE["mask_frac"])
    draw_emission_line_images(images, out_dir=HERE)
    print("wrote clump_escape_line_images.png, clump_escape_line_ratio_maps.png")
    profiles = radial_profile_set()
    line_maps.print_profile_checks(profiles)
    draw_radial_profile_set(profiles, out_dir=HERE)
    print("wrote clump_escape_projected_profiles.png, clump_escape_radial_profiles.png")


if __name__ == "__main__":
    main()
