#!/bin/bash
# A clump in the shadow of an opaque clump, ionized only by the diffuse
# field: the three-clump table, the transported and the on-the-spot runs
# (8 threads each; the logs carry the absorption ledger and a WALL line),
# then the figure and the executed notebook.
# set -e: a failed step stops the script, so the figure never uses the
# outputs of an earlier run.
set -e
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
run() { /usr/bin/time -f "WALL %e s" mpirun -np 1 ../../MoCHII.x "$1.in" > "$1.log" 2>&1; }
python3 make_clump_table.py
run transported
run on_the_spot
python3 plot_clump_shadow.py
jupyter-nbconvert --to notebook --execute --inplace clump_shadow.ipynb
