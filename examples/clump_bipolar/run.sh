#!/bin/bash
# Clumps in a bicone (cone_opening = 40 deg) and the same clumps over the
# whole sphere: the two runs with peel-off images toward the pole and the
# equator, then for each the escape along 162 directions from its
# converged state (restart_file, gas_niter = 0), the figures and the
# executed notebook.  8 threads each; the logs carry the absorption
# ledger and a WALL line.
# set -e: a failed step stops the script, so the figures never use the
# outputs of an earlier run.
set -e
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
run() { /usr/bin/time -f "WALL %e s" mpirun -np 1 ../../MoCHII.x "$1.in" > "$1.log" 2>&1; }
run bipolar
run isotropic
run bipolar_directions
run isotropic_directions
python3 plot_clump_bipolar.py
jupyter-nbconvert --to notebook --execute --inplace clump_bipolar.ipynb
