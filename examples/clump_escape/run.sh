#!/bin/bash
# Picket-fence escape of ionizing photons through opaque clumps:
# clump_f_cov = 0.3, 1, 3 and the f_cov = 1 population with dust (8 threads
# each; the logs carry the absorption ledger and a WALL line), the
# RSA and independent reference ensembles (reference_placements.npz,
# several minutes on 8 cores), the figure and the executed notebook.
# set -e: a failed step stops the script, so the figure never uses the
# outputs of an earlier run.
set -e
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
run() { /usr/bin/time -f "WALL %e s" mpirun -np 1 ../../MoCHII.x "$1.in" > "$1.log" 2>&1; }
for b in fcov03 fcov1 fcov3 fcov1_dust; do run $b; done
python3 clump_escape_analysis.py
python3 plot_clump_escape.py
jupyter-nbconvert --to notebook --execute --inplace clump_escape.ipynb
