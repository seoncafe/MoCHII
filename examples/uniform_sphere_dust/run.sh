#!/bin/bash
# The uniform sphere (n_H = 100 cm^-3, R = 4 pc) of the paper's Figures 12
# and 13 with metals, solve_te and dust, run with three dust settings
# (global_dgr at relative_DGR = 1 and 0.3, laursen09_live) and two dust
# emission treatments (equilibrium, SEDust stochastic).
# set -e: a failed run stops the script.
set -e
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
for base in sphere_global_dgr sphere_global_dgr03 sphere_laursen09 sphere_global_dgr_sed sphere_global_dgr03_sed sphere_laursen09_sed sphere_laursen09_pah1 sphere_laursen09_pah1_sed; do
   mpirun -np 1 ../../MoCHII.x $base.in
done
