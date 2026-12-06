#!/usr/bin/env python3
"""Tables and figures of the clump_bipolar example.

Runs the same functions as clump_bipolar.ipynb (clump_bipolar_analysis.py):
the stellar escape of the bicone and the isotropic runs against the
uncovered sky of their realized populations (whole sky and by polar angle),
the check of the 162 directions, and the figures clump_bipolar_images.png
(ionizing-band peel-off images and projected H-beta images toward the pole
and the equator), clump_bipolar_escape.png, and the intrinsic line images and
line-ratio maps clump_bipolar_line_images.png, clump_bipolar_line_ratio_maps.png with
the check of the image luminosities against the emissivities, and the radial
profiles of the isotropic run clump_bipolar_projected_profiles.png,
clump_bipolar_radial_profiles.png (the bicone is not symmetric about the star).

    python3 plot_clump_bipolar.py
"""
import os

import matplotlib
matplotlib.use("Agg")

from clump_bipolar_analysis import (HERE, RUNS, direction_check,
                                    direction_run_summary, draw_escape,
                                    draw_images, measurement_rows,
                                    observer_luminosity, print_rows)
from clump_bipolar_analysis import (radial_profile_set, draw_radial_profile_set)
from clump_bipolar_analysis import (LINE_STYLE, draw_emission_line_images,
                                    emission_line_images)
import line_maps  # noqa: E402  (tools/python, put on the path above)


def main():
    rows = measurement_rows()
    print_rows(rows)
    for b in RUNS:
        print(b, "directions:", direction_check(b))
        print(b, "directions run:", direction_run_summary(b))
        print(b, "apparent L/L_star, clumps on the line (pole, equator):",
              observer_luminosity(b))
    draw_images(out=os.path.join(HERE, "clump_bipolar_images.png"))
    draw_escape(rows, out=os.path.join(HERE, "clump_bipolar_escape.png"))
    print("wrote clump_bipolar_images.png, clump_bipolar_escape.png")
    images, checks = emission_line_images()
    line_maps.report(images, checks, LINE_STYLE["mask_frac"])
    draw_emission_line_images(images, out_dir=HERE)
    print("wrote clump_bipolar_line_images.png, clump_bipolar_line_ratio_maps.png")
    profiles = radial_profile_set()
    line_maps.print_profile_checks(profiles)
    draw_radial_profile_set(profiles, out_dir=HERE)
    print("wrote clump_bipolar_projected_profiles.png, clump_bipolar_radial_profiles.png")


if __name__ == "__main__":
    main()
