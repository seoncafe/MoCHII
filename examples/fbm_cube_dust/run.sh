#!/bin/bash
# A 128^3 fBm density cube (Mach 2, mean n_H = 100 cm^-3; make_fbm_cube.py)
# with metals, solve_te and the SEDust stochastic dust emission, run with four
# dust settings (global_dgr at relative_DGR = 1 and 0.3, laursen09_live with
# f_ion_pah = 0 and 1).
# set -e: a failed run stops the script.
set -e
for base in fbm_global_dgr_sed fbm_global_dgr03_sed fbm_laursen09_sed fbm_laursen09_pah1_sed; do
   mpirun -np 8 ../../MoCHII.x $base.in
done
