#!/bin/bash
# The density cube of examples/density_cube with metals, solve_te and dust,
# run with three dust settings (global_dgr at relative_DGR = 1 and 0.3,
# laursen09_live) and two dust emission treatments (equilibrium, SEDust
# stochastic).
# set -e: a failed run stops the script.
set -e
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
for base in cube_global_dgr cube_global_dgr03 cube_laursen09 cube_global_dgr_sed cube_global_dgr03_sed cube_laursen09_sed; do
   mpirun -np 1 ../../MoCHII.x $base.in
done
