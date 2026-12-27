#!/bin/bash
# Clumpy Stromgren spheres: identical optically thin clumps (n_H = 1000 cm^-3,
# radius 0.01 pc) at filling factors 0.30, 0.10, 0.03, 0.01 and the smooth
# sphere of the same gas (H + He, T_e = 1e4 K), then the metal pair (smooth
# and eps = 0.10, solve_te) for the [S II] / [O II] density against the rms
# density.  Each run's wall time goes to walltime.txt.  Then the notebook
# is executed in place (its output cells hold the tables and the figures);
# without Jupyter, python3 ff_analysis.py prints the same tables.
# set -e: a failed run stops the script, so the analysis never reads the
# outputs of an earlier run.
set -e
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
/bin/rm -f walltime.txt
for b in hhe_eps1 hhe_eps030 hhe_eps010 hhe_eps003 hhe_eps001 \
         metal_eps1 metal_eps010; do
    s=$(date +%s)
    mpirun -np 1 ../../MoCHII.x $b.in > $b.log 2>&1
    echo "$b rc=0 wall_s=$(( $(date +%s) - s ))" >> walltime.txt
done
python3 -m nbconvert --to notebook --execute --inplace clump_filling_factor.ipynb
