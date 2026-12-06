#!/usr/bin/env python3
"""Summary and figure of the clump_external example.

Runs the same functions as clump_external.ipynb (clump_external_analysis.py)
and writes clump_external.png and the intrinsic line images and line-ratio
maps clump_external_line_images.png, clump_external_line_ratio_maps.png (with
the check of the image luminosities against the emissivities), and the radial
profiles about the center clump_external_projected_profiles.png,
clump_external_radial_profiles.png (with the shell mean of the transmission).
The transmission of every clump is cached in transmission_table.npz (computed
when absent, about 15 s on 8 cores).

    python3 plot_clump_external.py [--out clump_external.png]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")

from clump_external_analysis import (HERE, draw_figure,
                                     load_or_compute_transmission,
                                     print_summary, read_run, summary)
from clump_external_analysis import (radial_profile_set, draw_radial_profile_set)
from clump_external_analysis import (LINE_STYLE, draw_emission_line_images,
                                     emission_line_images)
import line_maps  # noqa: E402  (tools/python, put on the path above)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=os.path.join(HERE, "clump_external.png"))
    args = ap.parse_args()
    run = read_run()
    tt = load_or_compute_transmission(run)
    s = summary(run, tt)
    print_summary(s)
    draw_figure(run, tt, s, out=args.out)
    print("wrote", args.out)
    images, checks = emission_line_images()
    line_maps.report(images, checks, LINE_STYLE["mask_frac"])
    draw_emission_line_images(images, out_dir=HERE)
    print("wrote clump_external_line_images.png, clump_external_line_ratio_maps.png")
    profiles = radial_profile_set()
    line_maps.print_profile_checks(profiles)
    draw_radial_profile_set(profiles, out_dir=HERE,
                            extra=[("T", "transmission T (shell mean)")])
    print("wrote clump_external_projected_profiles.png, clump_external_radial_profiles.png")


if __name__ == "__main__":
    main()
