#!/bin/bash
# One clump as a single zone against the same sphere resolved on a 112^3
# grid, at seven densities, with the star 0.4 pc from the clump center: the
# hydrogen-only set at T_e = 1e4 K (hzone_n*, hcar_n*) and the set with He,
# C, N, O, Ne, S and solve_te (zone_n*, car_n*).  make_clump_table.py
# writes the one-row clump tables; each run's wall time goes to
# walltime.txt.  Then the notebook is executed in place (its output cells
# hold the tables and the figures); without Jupyter, python3 sz_analysis.py
# prints the same tables.
# set -e: a failed run stops the script, so the analysis never reads the
# outputs of an earlier run.
set -e
# one MPI process, whose threads share the grid (8 unless OMP_NUM_THREADS is set)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
python3 make_clump_table.py
/bin/rm -f walltime.txt
for n in 00010 00100 01000 01500 02000 03000 10000; do
    for kind in hzone hcar zone car; do
        s=$(date +%s)
        mpirun -np 1 ../../MoCHII.x ${kind}_n$n.in > ${kind}_n$n.log 2>&1
        echo "${kind}_n$n rc=0 wall_s=$(( $(date +%s) - s ))" >> walltime.txt
    done
done
# the n_H = 10 cm^-3 resolved run again with 2^23 packets: a check of the
# Monte Carlo sampling of the photons above 35 eV in the resolved cells
s=$(date +%s)
mpirun -np 1 ../../MoCHII.x car_n00010_2p23.in > car_n00010_2p23.log 2>&1
echo "car_n00010_2p23 rc=0 wall_s=$(( $(date +%s) - s ))" >> walltime.txt
python3 -m nbconvert --to notebook --execute --inplace clump_single_zone.ipynb
