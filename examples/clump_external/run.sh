#!/bin/bash
# Clumps lit by an isotropic external field (no star): the run (8
# threads; the log carries the absorption ledger and a WALL line), the
# transmission of the field to every clump from the realized population
# (transmission_table.npz, recomputed here), the figure and the executed
# notebook.
# set -e: a failed step stops the script, so the figure never uses the
# outputs of an earlier run.
set -e
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
run() { /usr/bin/time -f "WALL %e s" mpirun -np 1 ../../MoCHII.x "$1.in" > "$1.log" 2>&1; }
run external
/bin/rm -f transmission_table.npz
python3 plot_clump_external.py
jupyter-nbconvert --to notebook --execute --inplace clump_external.ipynb
