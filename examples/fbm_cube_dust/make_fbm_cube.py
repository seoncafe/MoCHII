"""Build the fractional-Brownian-motion (lognormal) density cube of this
example with fbm3d (Seon 2012; Seon & Draine 2016): Mach number 2, natural
mixing of forcing modes (b = 0.4), 128^3 cells, the density minimum moved to
the cube center (where the source sits), no empty cells.  The field is
normalized to mean 1 and scaled to the mean hydrogen density NH_MEAN.

    python3 make_fbm_cube.py [NH_MEAN]
"""
import os
import sys

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.expanduser("~/GitHub/fbm3d"))
from fbm_lib import fbm3d_ISM  # noqa: E402

N = 128
MACH = 2.0
SEED = 20261214
NH_MEAN = float(sys.argv[1]) if len(sys.argv) > 1 else 100.0

cube = fbm3d_ISM(N, N, N, mach=MACH, seed=SEED, dtype="float64", centering="min")
rho = cube.data / cube.data.mean()
nH = NH_MEAN * rho
hdr = fits.Header()
hdr["MACH"] = (MACH, "Mach number of the fbm3d_ISM field")
hdr["BVALUE"] = (cube.bvalue, "forcing parameter b")
hdr["SEED"] = (cube.seed, "random seed")
hdr["SIGMA_G"] = (cube.sigma_g, "sigma of ln(rho)")
hdr["SLOPE"] = (cube.slope_ln, "power-spectrum slope of rho")
hdr["NH_MEAN"] = (NH_MEAN, "mean n_H [cm^-3]")
fits.PrimaryHDU(nH, header=hdr).writeto("fbm_M2_N128.fits.gz", overwrite=True)
c = N // 2
print(f"mean {nH.mean():.4f}  min {nH.min():.4g}  max {nH.max():.4g}  "
      f"std/mean {nH.std() / nH.mean():.4f}  sigma_ln {np.log(nH).std():.4f}")
print(f"argmin {np.unravel_index(nH.argmin(), nH.shape)}  center cell value {nH[c, c, c]:.4g}")
